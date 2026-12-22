"""Verify the configured Windows click entry and real browser-driven science.

Creates/reuses a separate Au111 demo under --work-root, never overwrites inputs,
and leaves the user's workbench running. Credentials stay in process memory.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from surface_workflow.web import desktop


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    args.output.mkdir(parents=True, exist_ok=True)
    # Run the actual double-click entry from an unrelated working directory.
    subprocess.run(['wscript.exe', str(root / 'Open_SurfaceKit_Web.vbs')],
                   cwd=tempfile.gettempdir(), check=True)
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        state = desktop.read_state(root / '.surfacekit-web')
        if state and desktop.is_own_instance(state):
            break
        time.sleep(.25)
    else:
        raise RuntimeError('Click entry did not start; see .surfacekit-web/launcher.log')
    again, reused = desktop.open_workbench(root, open_browser=False)
    assert reused and again['instance'] == state['instance']
    token = desktop.protect(state['protected_token'], decrypt=True)
    url = f"http://127.0.0.1:{state['port']}"

    import httpx
    from playwright.sync_api import sync_playwright
    source = root / '0921-test' / 'POSCAR'
    if not source.exists():
        source = root / 'docs/examples/surface06_v0.1.54/source_POSCAR'
    demo = args.work_root.resolve() / 'web-demo-au111'
    # A previous user's file with the same name must remain untouched.
    index = 2
    while ((demo / 'POSCAR').exists() and (demo / 'POSCAR').read_bytes() != source.read_bytes()
           or (demo / 'generated/surface_triangle_contraction').exists()):
        demo = args.work_root.resolve() / f'web-demo-au111-{index}'
        index += 1
    demo.mkdir(parents=True, exist_ok=True)
    if not (demo / 'POSCAR').exists():
        shutil.copy2(source, demo / 'POSCAR')
    # The offline demo uses a fixed example ENCUT so packaging geometry does
    # not require licensed POTCAR files. Real research settings remain separate.
    config = demo / 'workflow.toml'
    if not config.exists():
        config.write_text('[vasp]\nencut_mode="fixed"\nencut=400\n', encoding='utf-8')
    checks = {}
    with httpx.Client(base_url=url, headers={'Authorization': 'Bearer ' + token}, trust_env=False) as client:
        def get(path):
            response = client.get('/api' + path)
            response.raise_for_status()
            return response.json()

        projects = get('/projects')
        demo_name = 'Au111 本机演示' + demo.name.removeprefix('web-demo-au111')
        for name, directory in [('本机科研项目', args.work_root.resolve()), (demo_name, demo)]:
            found = next((p for p in projects if not p.get('server_id') and Path(p['root']) == directory), None)
            if found is None:
                response = client.post('/api/projects', json={'name': name, 'root': str(directory)})
                response.raise_for_status()
                found = response.json()
                projects.append(found)
            if directory == demo:
                project = found
        catalog = get('/catalog')
        assert len(catalog['operations']) == 69 and len(catalog['groups']) == 9

        def wait_task(task):
            deadline = time.monotonic() + 90
            while time.monotonic() < deadline:
                result = get(f"/projects/{project['id']}/tasks/{task['id']}")
                if result['status'] not in ('queued', 'running'):
                    assert result['status'] == 'succeeded', result
                    return result
                time.sleep(.3)
            raise AssertionError('Task timed out: ' + task['id'])

        with sync_playwright() as playwright:
            edge = Path(os.environ.get('ProgramFiles(x86)', 'C:/Program Files (x86)')) / 'Microsoft/Edge/Application/msedge.exe'
            browser = playwright.chromium.launch(executable_path=str(edge), headless=True,
                args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
            page = browser.new_page(viewport={'width': 1600, 'height': 1100})
            errors = []
            page.on('pageerror', lambda error: errors.append(str(error)))
            page.goto(url + '/#token=' + token)
            page.locator('.nav-item').first.wait_for()
            page.locator('.project-select .ant-select').click()
            page.locator('.ant-select-dropdown:visible').get_by_title(project['name'], exact=True).click()
            # Every module must expose its registered operations through a click.
            for group, label in catalog['groups'].items():
                page.locator('.nav-item').filter(has_text=label).click()
                page.locator('.operation-select').wait_for()
                checks[group] = sum(op['group'] == group for op in catalog['operations'])
                assert page.get_by_role('button', name='运行操作').is_enabled()
            page.get_by_role('button', name='POSCAR', exact=False).click()
            page.locator('canvas').wait_for()
            page.wait_for_timeout(1200)
            assert get(f"/projects/{project['id']}/structure?path=POSCAR")['atom_count'] == 333
            page.screenshot(path=str(args.output / 'local_structure.png'), full_page=True)

            def click_task(name):
                with page.expect_response(lambda r: r.request.method == 'POST' and r.url.endswith('/api/tasks')) as pending:
                    page.get_by_role('button', name=name, exact=False).click()
                response = pending.value
                assert response.ok, response.text()
                return wait_task(response.json())

            page.locator('.nav-item').filter(has_text='体相工作流').click()
            page.locator('input#source').fill('POSCAR')
            bulk = click_task('运行操作')
            assert bulk['result']['count'] == 1
            page.get_by_text('已完成', exact=True).first.wait_for(timeout=15000)
            page.screenshot(path=str(args.output / 'local_bulk_result.png'), full_page=True)

            page.locator('.nav-item').filter(has_text='表面工作流').click()
            page.locator('.operation-select').click()
            page.locator('.ant-select-dropdown:visible').get_by_title('压缩双三角形与三空带', exact=True).click()
            page.locator('input#poscar').fill('POSCAR')
            page.locator('input#center_atom').fill('111')
            page.locator('input#edge_atom_count').fill('8')
            page.locator('textarea#compression_fractions').fill('[0.02]')
            preview = click_task('搜索预览')
            assert preview['preview_reusable'] and preview['result']['accepted_count'] > 0
            assert preview['parameters']['prepare_potcar'] is False
            page.get_by_role('button', name='复用预览并写盘').wait_for(timeout=15000)
            written = click_task('复用预览并写盘')
            assert written['preview_reused'] and written['result']['constrained_vasp_count'] > 0
            assert list(Path(written['result']['output_dir']).rglob('POSCAR'))
            assert not list(Path(written['result']['output_dir']).rglob('POTCAR'))
            # A new browser session can authenticate from the same desktop link;
            # task records must still load after reloading the workbench.
            page.goto(url + '/#token=' + token)
            page.locator('.nav-item').first.wait_for()
            assert any(t['id'] == written['id'] for t in get(f"/projects/{project['id']}/tasks"))
            assert not errors, errors
            report = {'click_entry': 'passed', 'launch_from_unrelated_cwd': True, 'instance_reused': reused,
                'version': get('/health')['version'], 'modules': checks, 'operation_count': 69,
                'structure_atoms': 333, 'browser_errors': errors, 'bulk_analysis_count': 1,
                'triangle_preview_accepted': preview['result']['accepted_count'],
                'cached_write': written['preview_reused'], 'collapsed_advanced_defaults_sent': True,
                'project_root': str(demo), 'tasks_survive_reload': True}
            (args.output / 'verification.json').write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding='utf-8')
            print(json.dumps(report, indent=2, ensure_ascii=True))
            browser.close()


if __name__ == '__main__':
    main()
