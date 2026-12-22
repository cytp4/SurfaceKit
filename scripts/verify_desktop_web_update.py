"""Exercise the updated UI on the actual desktop service, using sample files.

Credentials stay in memory; existing user files/records are preserved. No model,
cluster or VASP submission is used, and the desktop service stays running.
"""
from __future__ import annotations

import base64
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
import time
import uuid

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import httpx
from playwright.sync_api import sync_playwright
from surface_workflow.web import desktop
from surface_workflow.web import tasks
from surface_workflow.web.editor_backend.poscar import PoscarDocument
from surface_workflow.web.storage import Store


def main(argv=None):
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Report directory; use a new directory to preserve earlier acceptance evidence.')
    parser.add_argument('--latest-features', action='store_true', help='Also check MP sample browsing, display repeats, Brillouin zones and thinking-depth controls; no external accounts used.')
    args = parser.parse_args(argv)
    output = (args.output or root / 'diagnostics_20261125' / 'desktop_web_update').resolve()
    output.mkdir(parents=True, exist_ok=True)
    project_root = output / ('example-' + uuid.uuid4().hex[:8])
    project_root.mkdir()
    source = root / '0921-test/POSCAR'
    if not source.exists():
        source = root / 'docs/examples/surface06_v0.1.54/source_POSCAR'
    shutil.copy2(source, project_root / 'POSCAR')
    shutil.copy2(root / 'tests/fixtures/editor/POSCAR-Si111', project_root / 'Si.vasp')
    # This is a local fixture for the completed-download browser, never a claim
    # that a Materials Project download or paid request took place.
    sample_batch = uuid.uuid4().hex
    mp_saved_path = 'mp-edited/POSCAR'
    latest_checks = {}
    if args.latest_features:
        sample_directory = project_root / 'sample-downloads' / 'Cu_only'
        sample_directory.mkdir(parents=True)
        for index in range(6):
            (sample_directory / f'POSCAR_Cu_{index}').write_text(
                'Cu\n1\n4 0 0\n0 4 0\n0 0 4\nCu\n1\nDirect\n0 0 0\n', encoding='utf-8')
        sample_task = tasks.task_root(project_root) / sample_batch
        sample_task.mkdir()
        tasks.atomic(sample_task / 'status.json', {'operation': 'mp_download', 'status': 'succeeded',
                     'id': sample_batch, 'created': time.time()})
        tasks.atomic(sample_task / 'result.json', {'output_dir': str(sample_directory.parent),
                     'elements': ['Cu'], 'verification_fixture': True})
    original = (project_root / 'POSCAR').read_bytes()
    store = Store(root / '.surfacekit-web')
    before = {kind: {r['id'] for r in store.list(kind)} for kind in ('project', 'server', 'conversation')}
    state = desktop.read_state(store.root)
    assert state and desktop.is_own_instance(state), 'Start the desktop service first.'
    token = desktop.protect(state['protected_token'], decrypt=True)
    url = f"http://127.0.0.1:{state['port']}"
    with httpx.Client(base_url=url, headers={'Authorization': 'Bearer ' + token}, trust_env=False) as client:
        response = client.post('/api/projects', json={'name': '本机新版功能验收', 'root': str(project_root)})
        response.raise_for_status()
        project = response.json()
        prefix = f"/api/projects/{project['id']}/structure-editor/"
        catalog = client.get('/api/catalog').json()
        assert len(catalog['groups']) == 9 and len(catalog['operations']) == 69
        assert client.get('/').content == (root / 'surface_workflow/web/static/index.html').read_bytes()
        print('Desktop service: latest index, 9 groups, 69 operations', flush=True)
        errors, failed_assets = [], []
        saved_path = 'browser-edited/POSCAR'
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(
                executable_path='C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe', headless=True,
                args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
            page = browser.new_page(viewport={'width': 1800, 'height': 1300}, accept_downloads=True)
            page.on('pageerror', lambda error: errors.append(str(error)))
            page.on('response', lambda response: failed_assets.append(response.url)
                    if ('/assets/' in response.url or '/structure-editor/' in response.url)
                    and response.status >= 400 else None)
            page.add_init_script('localStorage.setItem("surfacekit.assistant.view",' +
                                 json.dumps(json.dumps({'project_id': project['id'], 'group': '04'})) + ');')
            page.goto(url + '/#token=' + token)
            page.locator('.nav-item').first.wait_for()
            for group in catalog['groups']:
                page.locator('.nav-item').filter(has=page.locator('.nav-num', has_text=group)).click()
                assert page.locator('.operation-select').is_visible()
            page.locator('.nav-item').filter(has_text='表面工作流').click()
            page.locator('.file-row').filter(has_text='POSCAR').first.click()
            page.locator('iframe[title="SurfaceKit WEAS ASE 结构编辑器"]').wait_for()
            page.locator('.operation-select').click()
            page.locator('.ant-select-dropdown:visible').get_by_title('压缩双三角形与三空带', exact=True).click()
            page.locator('#center_atom').fill('1')

            def edit():
                page.get_by_role('tab', name='编辑结构', exact=True).click()
                frame = page.frame_locator('iframe[title="SurfaceKit WEAS ASE 结构编辑器"]')
                frame.frame_locator('#viewer').locator('#loading').wait_for(state='hidden', timeout=90000)
                return frame

            frame = edit()
            frame.locator('#metric-atoms').filter(has_text='333').wait_for()
            assert page.locator('canvas').count() == 0
            frame.locator('#export-btn').click()
            with page.expect_download() as download:
                frame.locator('#download-poscar').click()
            assert Path(download.value.path()).read_bytes() == original
            frame.locator('#export-dialog .close-dialog').click()
            frame.locator('#indices').fill('1')
            frame.locator('#select-indices').click()
            frame.get_by_role('button', name='编辑', exact=True).click()
            frame.locator('#replace-element').fill('Pt')
            frame.locator('#replace-btn').click()
            frame.locator('#edit-count').filter(has_text='1 步').wait_for()
            frame.get_by_role('button', name='选择', exact=True).click()
            frame.locator('#indices').fill('2')
            frame.locator('#select-indices').click()
            frame.get_by_role('button', name='编辑', exact=True).click()
            frame.locator('#delete-btn').click()
            frame.locator('#metric-atoms').filter(has_text='332').wait_for()
            page.screenshot(path=str(output / 'editor-au.png'), full_page=True)
            frame.locator('#export-btn').click()
            frame.locator('#save-target').fill(saved_path)
            with page.expect_response(lambda response: response.url.endswith('/structure-editor/save')) as saved:
                frame.locator('#save-to-project').click()
            assert saved.value.ok
            edit()
            assert page.locator('#center_atom').input_value() == '332'
            page.get_by_role('button', name='使用选中文件作为输入').click()
            assert page.locator('#poscar').input_value() == saved_path
            counts = PoscarDocument((project_root / saved_path).read_bytes(), 'POSCAR').export()[1]['counts']
            assert counts == [331, 1]
            assert (project_root / 'POSCAR').read_bytes() == original
            print('Actual desktop editor: no-op export, replace/delete/save, workflow input mapping passed', flush=True)

            page.locator('.path-input input, input.path-input').fill('.')
            page.locator('.path-input input, input.path-input').press('Enter')
            page.locator('.file-row').filter(has_text='Si.vasp').first.click()
            page.locator('iframe[title="SurfaceKit WEAS ASE 结构编辑器"]').wait_for()
            frame = edit()
            frame.get_by_role('button', name='钝化', exact=True).click()
            frame.locator('#pass-source').select_option('top')
            frame.locator('#pass-direction').select_option('tetrahedral')
            frame.locator('#pass-preview-btn').click()
            frame.locator('#preview-info').filter(has_text='候选原子 9').wait_for()
            assert frame.locator('#metric-atoms').inner_text() == '27'
            frame.locator('#pass-apply').click()
            frame.locator('#metric-atoms').filter(has_text='36').wait_for()
            page.screenshot(path=str(output / 'editor-si.png'), full_page=True)
            frame.locator('#undo').click()
            frame.locator('#metric-atoms').filter(has_text='27').wait_for()
            page.get_by_role('tab', name='文件查看', exact=True).click()
            assert page.locator('iframe').count() == 0
            page.get_by_role('button', name='历史对话', exact=True).click()
            empty_history = page.get_by_text('没有符合条件的历史对话', exact=True)
            empty_history.wait_for()
            page.keyboard.press('Escape')
            empty_history.wait_for(state='hidden')
            page.locator('header').get_by_role('button', name='设置').click()
            page.get_by_role('dialog').get_by_role('button', name='测试连接', exact=True).wait_for()
            if args.latest_features:
                page.get_by_role('dialog').evaluate(
                    'el => Promise.allSettled(el.getAnimations({subtree:true}).map(animation => animation.finished))')
                for depth in ('关闭思考', '低（low）', '高（high）', '最高（max）'):
                    page.locator('#thinking_depth').click()
                    dropdown = page.locator('.ant-select-dropdown:visible')
                    dropdown.evaluate('el => Promise.allSettled(el.getAnimations().map(animation => animation.finished))')
                    dropdown.get_by_text(depth, exact=True).click()
                latest_checks['thinking_depth_choices_without_saving'] = '4/4'
                page.screenshot(path=str(output / 'thinking-depth.png'), full_page=True)
            page.get_by_role('dialog').get_by_role('button', name=re.compile(r'取\s*消')).click()
            page.get_by_role('dialog').wait_for(state='hidden')
            page.locator('header').get_by_role('button', name='服务器').click()
            page.get_by_text('SSH 登录方式', exact=True).wait_for()
            page.keyboard.press('Escape')
            if args.latest_features:
                page.locator('.nav-item').filter(has_text='结构输入').click()
                page.locator('.file-row').filter(has_text='POSCAR_Cu_5').click()
                frame = edit()
                frame.locator('#metric-atoms').filter(has_text='1').wait_for()
                frame.locator('#cell-kind').filter(has_text='原胞').wait_for()
                frame.locator('#repeat-c').fill('2')
                frame.locator('#repeat-form button[type=submit]').click()
                frame.locator('#view-label').filter(has_text='1 × 1 × 2').wait_for()
                frame.get_by_role('button', name='2×2×1', exact=True).click()
                frame.locator('#view-label').filter(has_text='2 × 2 × 1').wait_for()
                inner = next(f for f in page.frames if f.url.endswith('editor-frame.html'))
                camera = inner.evaluate('window.__editorViewer.v.tjs.camera.position.toArray()')
                frame.locator('#rotate-view').click()
                canvas = frame.frame_locator('#viewer').locator('canvas').first
                canvas.scroll_into_view_if_needed()
                box = canvas.bounding_box()
                x, y = box['x'] + box['width'] * .5, box['y'] + box['height'] * .55
                page.mouse.move(x, y)
                page.mouse.down()
                page.mouse.move(x + 85, y - 32, steps=8)
                page.mouse.up()
                assert inner.evaluate('window.__editorViewer.v.tjs.camera.position.toArray()') != camera
                frame.locator('#open-bz').click()
                frame.locator('#bz-view canvas').wait_for()
                frame.locator('#bz-status').filter(has_text='Å⁻³').wait_for()
                assert frame.locator('#bz-basis').input_value() == 'primitive'
                assert frame.locator('#bz-basis option').count() == 1
                assert frame.locator('#bz-status').filter(has_text='输入晶胞基底').count() == 1
                page.screenshot(path=str(output / 'brillouin-zone.png'), full_page=True)
                frame.get_by_role('button', name='关闭布里渊区', exact=True).click()
                assert frame.locator('#metric-revision').inner_text() == '0'
                frame.locator('#export-btn').click()
                frame.locator('#save-target').fill(mp_saved_path)
                with page.expect_response(lambda response: response.url.endswith('/structure-editor/save')) as mp_saved:
                    frame.locator('#save-to-project').click()
                assert mp_saved.value.ok
                page.locator('.file-selected').filter(has_text='POSCAR').wait_for()
                assert (project_root / mp_saved_path).read_bytes() == (sample_directory / 'POSCAR_Cu_5').read_bytes()
                latest_checks.update(mp_browser_and_save='passed (local sample fixture)',
                                     crystal_classification='passed', rotation='passed',
                                     display_repeats='1x1x2 and 2x2x1',
                                     brillouin_bases=['one combined simple-cubic 3D option'],
                                     display_preserves_poscar_bytes=True)
                print('Actual desktop: MP sample browsing, rotation, cell analysis, reciprocal views and thinking-depth controls passed', flush=True)
            assert not errors, errors
            assert not failed_assets, failed_assets
            browser.close()
        # Close only this verifier's two drafts, releasing all sample-only edits.
        cleanup_paths = (saved_path, mp_saved_path, 'POSCAR', 'Si.vasp') if args.latest_features else ('POSCAR', 'Si.vasp')
        for name in cleanup_paths:
            opened = client.post(prefix + 'open', json={'path': name})
            opened.raise_for_status()
            draft = opened.json()['state']
            unchanged = client.post(prefix + 'export', json={'session': draft['session'], 'revision': draft['revision']})
            unchanged.raise_for_status()
            if name == 'Si.vasp':
                assert base64.b64decode(unchanged.json()['base64']) == (project_root / name).read_bytes()
            closed = client.post(prefix + 'close', json={'session': draft['session'], 'revision': draft['revision']})
            closed.raise_for_status()
        if args.latest_features:
            listed = client.post(f"/api/projects/{project['id']}/mp-downloads/{sample_batch}/list", json={})
            listed.raise_for_status()
            row = next(item for item in listed.json()['entries'] if item['name'] == 'POSCAR_Cu_5')
            opened = client.post(prefix + 'open', json={'mp': {**row, 'task': sample_batch}})
            opened.raise_for_status()
            draft = opened.json()['state']
            client.post(prefix + 'close', json={'session': draft['session'], 'revision': draft['revision']}).raise_for_status()
        preserved = all(before[k] <= {r['id'] for r in store.list(k)} for k in before)
        assert preserved
    report = {'url': url, 'actual_desktop_service': True, 'operations': 69, 'module_navigation': '9/9',
              'editor_no_op_export': 'byte-identical', 'au_edited_species_counts': counts,
              'center_after_regroup': 332, 'saved_workflow_input': saved_path,
              'si_passivation_and_undo': [27, 36, 27], 'source_sha256': hashlib.sha256(original).hexdigest(),
              'existing_records_preserved': preserved, 'browser_errors': errors, 'failed_assets': failed_assets,
              'sample_project': str(project_root), 'service_left_running': True}
    if latest_checks:
        report['latest_features'] = latest_checks
    (output / 'verification.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=True, indent=2))


if __name__ == '__main__':
    main()
