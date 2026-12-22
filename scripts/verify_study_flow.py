"""End-to-end isolated transfer and Studio handoffs. No SSH, VASP or actual jobs."""

from pathlib import Path
from unittest.mock import patch
from playwright.sync_api import expect, sync_playwright
from surface_workflow.web.research import research
from . import verify_job_center as gateway

folders = {}
original = gateway.fixtures


def fixture(root):
    states = original(root)
    folders['server'] = root
    (root / 'workflow.toml').write_text(
        '[paths]\npotcar_root="test"\n[vasp]\npotcar_pbe_policy="manual"\n[scheduler]\ndry_run=false\n'
    )
    for el in ('Ag', 'P'):
        path = root / 'test' / el
        path.mkdir(parents=True)
        (path / 'POTCAR').write_text(f'VRHFIN = {el}: test\nENMAX = 350;\n')
    return states


def verify(port, token, space, actions):
    out = Path('build/checks')
    out.mkdir(parents=True, exist_ok=True)
    root = folders['server']
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome')
        context = browser.new_context(viewport=dict(width=1440, height=920))
        context.set_default_timeout(15000)
        errors = []

        def watch(page):
            page.on('pageerror', lambda e: errors.append(str(e)))
            page.on(
                'response',
                lambda r: errors.append((r.status, r.url.split('?')[0])) if r.status >= 400 else None,
            )

        context.on('page', watch)
        lib = context.new_page()
        lib.goto(f'http://127.0.0.1:{port}/?materials=1&space=offline#token=' + token)

        def click(page, text):
            page.get_by_text(text, exact=True).filter(visible=True).first.click()

        def shot(page, name):
            page.wait_for_timeout(300)
            page.screenshot(path=out / ('flow-' + name + '.png'))
            assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')

        click(lib, '新建研究任务')
        lib.get_by_label('新课题名称', exact=True).fill('离线研究')
        with context.expect_page() as opening:
            lib.locator('.ant-modal .ant-btn-primary').click()
        local = opening.value
        expect(local.locator('.latest')).to_contain_text('Ag64P')
        expect(local.locator('header').get_by_text('数据分析', exact=True)).to_have_count(0)
        click(local, '转到服务器')
        local.get_by_label('服务器工作目录').select_option(space)
        local.get_by_label('新课题名称', exact=True).fill('P–Ag 联动测试')
        shot(local, 'transfer')
        with context.expect_page() as opening:
            click(local, '创建并打开服务器任务')
        server = opening.value
        flow = server.locator('.sf-flow')
        expect(flow).to_contain_text('350 eV')
        expect(flow).to_contain_text('还没有计算记录')
        expect(flow).not_to_contain_text('7311')
        item = next(
            r for r in research(root, dict(action='list'))['records'] if r['name'] == 'P / Ag(111) 吸附'
        )
        version = item['versions'][0]
        assert version['origin']['offline'] and version['settings']['values']['encut'] == 350
        assert version['settings']['values']['sigma'] == 0.1
        shot(server, 'server')
        click(flow, '吸附静态能量')
        calc = server.locator('.calc-work')
        expect(calc.get_by_label('计算类型')).to_have_value('adsorption_static')
        click(calc, '预览计算输入')
        expect(calc.locator('pre')).to_contain_text('NSW = 0')
        click(calc, '生成计算文件')
        expect(calc.get_by_text('刷新结果')).to_be_visible()
        work = next((root / 'SurfaceKit' / item['id'] / 'calculations').iterdir())
        (work / 'OUTCAR').write_text('reached required accuracy')
        (work / 'OSZICAR').write_text('1 F= -1 E0= -200.15\n')
        click(calc, '刷新结果')
        expect(calc.get_by_text('保存吸附静态结果')).to_be_enabled()
        with context.expect_page() as opening:
            click(calc, '作业管理 ↗')
        jobs = opening.value
        expect(jobs.get_by_text('仅本次计算 ×')).to_be_visible()
        expect(jobs.locator('.jc-side')).to_contain_text('吸附静态能量')
        with context.expect_page() as opening:
            click(calc, '分析本次计算 ↗')
        analysis = opening.value
        expect(analysis.locator('.ac-table')).to_contain_text('-200.15')
        expect(analysis.locator('.ac-demo')).to_have_count(0)
        click(calc, '保存吸附静态结果')
        server.locator('.ant-modal-confirm .ant-btn-primary').click()
        expect(server.locator('.latest')).to_contain_text('V2')
        click(server, '研究流程')
        expect(flow).to_contain_text('-200.15000')
        shot(server, 'results')
        with context.expect_page() as opening:
            click(flow, '关联表面相图')
        phase = opening.value
        expect(phase.get_by_text('未找到匹配的清洁表面静态结果', exact=False)).to_be_visible()
        expect(phase.locator('.ph-main')).to_have_count(0)
        expect(local.locator('.latest')).to_contain_text('V1')
        # A prepared cutoff scan over the same V2. Verified results may prefill, never silently apply.
        click(flow, '核对结果')
        expect(calc.locator('.run-path').first).to_contain_text(work.name)
        click(calc, '新建')
        calc.get_by_label('计算方式').select_option('encut')
        calc.get_by_label('测试点序列').fill('400,450,500')
        click(calc, '预览计算输入')
        click(calc, '生成计算文件')
        expect(calc.get_by_text('刷新结果')).to_be_visible()
        points = sorted(work.parent.glob('*/point-*'))
        assert len(points) == 3
        for i, p in enumerate(points):
            (p / 'OUTCAR').write_text('reached required accuracy')
            (p / 'OSZICAR').write_text(f'1 F= -1 E0= {-200 - 0.001 * i}\n')
        click(calc, '刷新结果')
        click(calc, '带入计算参数')
        expect(server.locator('.params').get_by_label('ENCUT', exact=True)).to_have_value('400')
        expect(server.locator('.latest')).to_contain_text('V2')
        server.locator('.ant-modal:visible .ant-btn-primary').click()
        expect(server.locator('.latest')).to_contain_text('V3')
        expect(server.locator('.latest')).to_contain_text('400 eV')
        saved = next(t for t in research(root, dict(action='list'))['records'] if t['id'] == item['id'])
        assert saved['versions'][2]['digest'] == saved['versions'][1]['digest']
        assert points[0].parent.name in saved['versions'][2]['memo']
        assert not actions and not errors, errors
        print('Study flow passed')
        browser.close()


if __name__ == '__main__':
    with patch.object(gateway, 'fixtures', fixture):
        gateway.main(verify)
