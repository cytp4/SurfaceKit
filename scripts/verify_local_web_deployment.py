"""Check the installed desktop workbench without exposing its access token.

Creates/reuses an isolated local example project; never contacts SSH or a model
provider and never submits a VASP job. The final desktop service stays running.
"""
from pathlib import Path
import json
import shutil

import httpx
from playwright.sync_api import sync_playwright

from surface_workflow.web.desktop import is_own_instance, protect, read_state


def main():
    root = Path(__file__).resolve().parents[1]
    output = root / 'diagnostics_20261123' / 'local_web'
    output.mkdir(parents=True, exist_ok=True)
    state = read_state(root / '.surfacekit-web')
    assert state and is_own_instance(state), 'Start the desktop workbench first.'
    token = protect(state['protected_token'], decrypt=True)
    url = f"http://127.0.0.1:{state['port']}"
    source = root / '0921-test' / 'POSCAR'
    if not source.exists():
        source = root / 'docs/examples/surface06_v0.1.54/source_POSCAR'
    example = output / 'Au111'
    example.mkdir(exist_ok=True)
    if not (example / 'POSCAR').exists():
        shutil.copy2(source, example / 'POSCAR')
    with httpx.Client(base_url=url, headers={'Authorization': 'Bearer ' + token}, trust_env=False) as client:
        projects = client.get('/api/projects').json()
        for name, directory in [('SurfaceKit 本机工作目录', root), ('Au(111) 本机示例', example)]:
            existing = next((p for p in projects if p['root'] == str(directory) and not p.get('server_id')), None)
            if not existing:
                response = client.post('/api/projects', json={'name': name, 'root': str(directory)})
                response.raise_for_status()
                projects.append(response.json())
        project = next(p for p in projects if p['root'] == str(example))
        catalog = client.get('/api/catalog').json()
        health = client.get('/api/health').json()
        assert len(catalog['groups']) == 9 and len(catalog['operations']) == 69
        assert health['native_key_picker']
    errors, failed_assets = [], []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path='C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe', headless=True,
            args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        page = browser.new_page(viewport={'width': 1680, 'height': 1100}, device_scale_factor=1)
        page.on('pageerror', lambda error: errors.append(str(error)))
        page.on('response', lambda response: failed_assets.append(response.url)
                if '/assets/' in response.url and response.status >= 400 else None)
        # Set the example context only inside this isolated browser profile.
        page.add_init_script('localStorage.setItem("surfacekit.assistant.view", ' +
                             json.dumps(json.dumps({'project_id': project['id'], 'group': '04'})) + ');')
        page.goto(url + '/#token=' + token)
        page.get_by_text('项目文件', exact=True).wait_for(timeout=20000)
        page.get_by_role('button', name='POSCAR', exact=False).click()
        page.locator('canvas').wait_for()
        page.wait_for_timeout(800)
        page.screenshot(path=str(output / 'workbench.png'), full_page=True)
        for group in catalog['groups']:
            page.locator('.nav-item').filter(has=page.locator('.nav-num', has_text=group)).click()
            assert page.locator('.operation-select').is_visible()
        page.locator('.nav-item').filter(has_text='体相工作流').click()
        page.get_by_role('button', name='运行操作', exact=False).click()
        page.get_by_text('已完成', exact=True).first.wait_for(timeout=60000)
        page.locator('.nav-item').filter(has_text='作业管理').click()
        page.get_by_text('Linux 服务器队列与作业', exact=True).wait_for()
        assert page.get_by_role('button', name='查询 / 刷新').is_disabled()
        page.get_by_role('button', name='历史对话', exact=True).click()
        page.get_by_text('历史对话', exact=True).last.wait_for()
        page.keyboard.press('Escape')
        page.locator('header').get_by_role('button', name='设置').click()
        page.get_by_role('dialog').get_by_role('button', name='测试连接', exact=True).wait_for()
        page.keyboard.press('Escape')
        page.locator('header').get_by_role('button', name='服务器').click()
        page.get_by_text('SSH 登录方式', exact=True).wait_for()
        page.keyboard.press('Escape')
        page.locator('.nav-item').filter(has_text='表面工作流').click()
        panel = page.locator('.parameter-panel')
        for operation in ('局域registry滑移', 'C3边界构型搜索', '压缩双三角形与三空带', '准备全释放验证'):
            panel.locator('.operation-select').click()
            page.locator('.ant-select-dropdown:visible').get_by_text(operation, exact=True).click()
            panel.get_by_text('功能未完善，暂不提供使用。', exact=True).wait_for()
            assert panel.locator('.parameter-form, .run-actions').count() == 0
        page.set_viewport_size({'width': 1000, 'height': 1000})
        page.screenshot(path=str(output / 'workbench_compact.png'), full_page=True)
        assert not errors, errors
        assert not failed_assets, failed_assets
        browser.close()
    report = {'url': url, 'version': health['version'], 'groups': len(catalog['groups']),
              'operations': len(catalog['operations']), 'browser': 'Microsoft Edge',
              'structure_canvas': True, 'real_analysis_from_button': 'passed',
              'paused_surface_operations': '4/4 show notice without parameters or run controls',
              'module_navigation': '9/9', 'dialogs': ['SSH', 'DeepSeek', 'conversation history'],
              'page_errors': errors, 'failed_assets': failed_assets,
              'example_project': str(example), 'service_left_running': True}
    (output / 'verification.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=True, indent=2))


if __name__ == '__main__':
    main()
