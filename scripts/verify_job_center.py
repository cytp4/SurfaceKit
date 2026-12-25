"""Local Chrome acceptance with disposable run records and a fake scheduler."""

import asyncio
import json
import shutil
import socket
import tempfile
import threading
import time
import uuid
from pathlib import Path
from unittest.mock import patch

import uvicorn
from playwright.sync_api import expect, sync_playwright
from surface_workflow.web.app import create_app
from surface_workflow.web import bridge
from surface_workflow.web.research import _sample, research
from surface_workflow.web.research_runs import research_run
from surface_workflow.web.sftp_browser import ListingUnavailable


def fixtures(root):
    root.mkdir()
    (root / 'workflow.toml').write_text('[scheduler]\ndry_run=false\n')
    (root / 'POSCAR').write_bytes(_sample('ag_bulk'))
    (root / 'POTCAR').write_text('TITEL = TEST Ag demo\nENMAX = 249;\n')
    parent = research(root, dict(action='create', name='Ag · 模拟作业'))['changed']
    task = research(
        root, dict(action='create', name='Ag 体相测试', source='POSCAR', target=parent, expected=1)
    )['changed']
    states = {}
    for n in range(3):
        req = dict(target=task, version=1, profile='bulk_relax_isif2', queue='mem64', nodes=1)
        if not n:
            req.update(scan='encut', cutoffs=[300, 350, 400])
        info = research_run(root, dict(req, action='preview'))
        run = uuid.uuid4().hex
        rec = research_run(root, dict(req, action='prepare', run=run, fingerprint=info['fingerprint']))[
            'record'
        ]
        if n == 2:
            continue
        for i, c in enumerate(rec.get('cases', [rec])):
            folder = root / rec['path'] / c.get('name', '')
            jid = str(7310 + i + n * 10)
            states[jid] = (['PEND', 'RUN', 'DONE'][i] if not n else 'EXIT', str(folder))
            c.update(status='submitted', job_id=jid)
            (folder / 'submit_info.json').write_text(
                json.dumps(dict(status='submitted', job_id=jid, workdir=str(folder)))
            )
            if n or i:
                (folder / 'OSZICAR').write_text('1 F= -10 E0= -10.5\n2 F= -10.5 E0= -11.35\nDAV: 7  -3.2\n')
                (folder / 'OUTCAR').write_text(
                    'TOTAL-FORCE (eV/Angst)\n----\n' + ' 0 0 0 .03 0 .04\n' * 4 + '----\n'
                )
            if n:
                (folder / 'CONTCAR').write_bytes((folder / 'POSCAR').read_bytes())
                (folder / 'cal.out').write_text('ZBRENT: fatal error')
        (root / '.surfacekit-web/research/runs' / task / (run + '.json')).write_text(json.dumps(rec))
    return states


def verify(port, token, space, actions):
    out = Path('build/checks')
    out.mkdir(exist_ok=True, parents=True)
    root = f'http://127.0.0.1:{port}/'
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome')
        ctx = browser.new_context(viewport={'width': 1440, 'height': 900})
        ctx.set_default_timeout(10000)
        errors = []

        def watch(p):
            p.on('pageerror', lambda e: errors.append(str(e)))
            p.on(
                'response',
                lambda r: (
                    errors.append(str(r.status) + ' ' + r.url.split('?')[0]) if r.status >= 400 else None
                ),
            )

        ctx.on('page', watch)
        home = ctx.new_page()
        home.goto(root + '?space=offline#token=' + token)
        with ctx.expect_page() as created:
            home.get_by_text('作业管理', exact=True).click()
        jobs = created.value
        table = jobs.locator('.jc-scroll tbody tr')
        side = jobs.locator('.jc-side')
        expect(table).to_have_count(8)
        expect(side.locator('.jc-plot')).to_be_visible()

        def snap(name):
            jobs.wait_for_timeout(350)
            jobs.screenshot(path=out / (name + '.png'))
            assert jobs.evaluate('document.documentElement.scrollWidth<=innerWidth')

        snap('jobs-dashboard')
        jobs.get_by_label('作业状态筛选').select_option('completed')
        expect(table).to_have_count(3)
        expect(table.first.locator('.jc-badge')).to_have_text('已完成')
        expect(table.first).to_contain_text('LSF · DONE')
        jobs.get_by_text('重置', exact=True).click()
        jobs.locator('.jc-cards button').nth(4).click()
        expect(table).to_have_count(1)
        expect(side.locator('.jc-badge')).to_have_text('计算失败')
        expect(side).to_contain_text('ZBRENT')
        expect(side.get_by_text('终止作业')).to_have_count(0)
        jobs.get_by_text('重置', exact=True).click()
        jobs.set_viewport_size(dict(width=390, height=844))
        snap('jobs-mobile')
        assert jobs.locator('.jc-scroll').evaluate('el => el.scrollWidth <= el.clientWidth')
        jobs.get_by_label('作业状态筛选').select_option('simulation')
        expect(table).to_have_count(1)
        expect(side).to_contain_text('未提交到 LSF')
        jobs.get_by_text('重置', exact=True).click()
        jobs.set_viewport_size(dict(width=1440, height=900))
        jobs.get_by_label('工作目录', exact=True).select_option('all')
        expect(table).to_have_count(10)
        expect(jobs.get_by_label('筛选课题').locator('option')).to_have_count(3)
        jobs.get_by_label('筛选课题').select_option(index=1)
        expect(table).to_have_count(5)
        expect(jobs.get_by_label('选择本页可终止作业')).to_be_disabled()
        jobs.get_by_label('工作目录', exact=True).select_option(space)
        expect(table).to_have_count(5)
        jobs.get_by_label('搜索作业').fill('7311')
        expect(table).to_have_count(1)
        expect(side).to_contain_text('0.0500')
        expect(side).to_contain_text('350 eV')
        expect(side).to_contain_text('静态单点')
        snap('jobs-monitor')
        side.get_by_text('查询 LSF 历史与实时输出').click()
        expect(side).to_contain_text('bpeek 7311')
        side.get_by_text('计算输入').click()
        expect(side).to_contain_text('ENCUT = 350')
        with ctx.expect_page() as opened:
            side.get_by_text('查看计算记录').click()
        task = opened.value
        expect(task.locator('.calc-work .run-path').first).to_be_visible()
        expect(task.get_by_label('查看测试点')).to_have_value('1')
        task.locator('.ant-modal:visible .ant-modal-close').click()
        with ctx.expect_page() as opened:
            task.get_by_text('作业管理', exact=True).click()
        expect(opened.value.locator('.jc-scroll tbody tr')).to_have_count(5)
        opened.value.close()
        jobs.get_by_text('重置', exact=True).click()
        jobs.get_by_label('计算类型筛选').select_option('ENCUT 收敛')
        expect(table).to_have_count(3)
        jobs.get_by_label('选择本页可终止作业').check()
        jobs.get_by_text('终止所选 (2)').click()
        jobs.locator('.ant-modal-confirm .ant-btn-default').click()
        assert not actions
        jobs.get_by_text('终止所选 (2)').click()
        jobs.locator('.ant-modal-confirm .ant-btn-primary').click()
        expect(table.filter(has_text='终止待确认')).to_have_count(2)
        assert set(actions) == {'7310', '7311'}
        jobs.get_by_text('重置', exact=True).click()
        jobs.get_by_label('搜索作业').fill('7320')
        expect(side).to_contain_text('ZBRENT')
        side.get_by_text('从 CONTCAR 续算').click()
        jobs.locator('.ant-modal-confirm .ant-btn-primary').click()
        with ctx.expect_page() as opened:
            jobs.get_by_text('核对新算例').click()
        expect(opened.value.locator('.calc-work .run-path').first).to_contain_text('已准备')
        expect(opened.value.locator('.latest')).to_contain_text('续算')
        jobs.get_by_text('服务器资源', exact=True).click()
        expect(jobs.locator('.remote-jobs')).to_be_visible()
        assert not errors, errors
        print('Job center browser tests passed')
        browser.close()


def main(check=verify):
    with tempfile.TemporaryDirectory() as tmp, socket.socket() as sock:
        app = create_app(tmp)
        root = Path(tmp) / 'workspace'
        states = fixtures(root)
        actions = []
        profile = app.state.store.put(
            'server', dict(name='模拟计算节点', username='fixture', host='localhost', port=22)
        )
        project = app.state.store.put(
            'project', dict(name='隔离项目', root=str(root), server_id=profile['id'])
        )
        clone = Path(tmp) / 'archive'
        shutil.copytree(root / '.surfacekit-web', clone / '.surfacekit-web')
        app.state.store.put('project', dict(name='对照目录', root=str(clone), server_id=profile['id']))

        async def loopback(profile, request):
            if request['action'] == 'job_read':
                assert request['root'] == '~'
            else:
                assert Path(request['root']) in (root, clone)
            return await asyncio.to_thread(bridge.dispatch, request)

        async def without_sftp(profile):
            raise ListingUnavailable

        app.state.executor.call_remote = loopback
        app.state.executor.connect = without_sftp

        def query(command, **kwargs):
            if command[0] in ('bhist', 'bpeek'):
                return dict(status='ok', output=' '.join(command))
            if command[0] == 'bkill':
                actions.append(command[1])
                return dict(status='ok', output='fixture')
            assert command[0] == 'bjobs'
            return dict(
                status='ok',
                output='\n'.join(
                    f'Job <{jid}>, User <fixture>, Status <{s}>, Queue <mem64>\nSubmitted from host <test>, CWD <{path}>;'
                    for jid, (s, path) in states.items()
                ),
            )

        with (
            patch('surface_workflow.web.job_center.getpass.getuser', return_value='fixture'),
            patch('surface_workflow.workflows.jobs._run_lsf_command', side_effect=query),
        ):
            sock.bind(('127.0.0.1', 0))
            sock.listen()
            server = uvicorn.Server(uvicorn.Config(app, log_level='warning'))
            worker = threading.Thread(target=server.run, kwargs={'sockets': [sock]}, daemon=True)
            worker.start()
            try:
                for _ in range(200):
                    if server.started:
                        break
                    time.sleep(0.05)
                check(sock.getsockname()[1], app.state.token, project['id'], actions)
            finally:
                server.should_exit = True
                worker.join(timeout=10)


if __name__ == '__main__':
    main()
