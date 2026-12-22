"""Chrome acceptance via disposable projects and the job center's fake scheduler."""

import csv
from pathlib import Path
from xml.etree import ElementTree

from playwright.sync_api import expect, sync_playwright
from .verify_job_center import main as serve


def verify(port, token, space, actions):
    out = Path('build/checks')
    out.mkdir(exist_ok=True, parents=True)
    base = f'http://127.0.0.1:{port}/'
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome')
        ctx = browser.new_context(viewport={'width': 1440, 'height': 940})
        ctx.set_default_timeout(15000)
        errors = []

        def watch(page):
            page.on('pageerror', lambda e: errors.append(str(e)))
            page.on('response', lambda r: errors.append(r.url.split('?')[0]) if r.status >= 400 else None)

        ctx.on('page', watch)
        home = ctx.new_page()
        home.goto(base + '?space=offline#token=' + token)
        with ctx.expect_page() as opening:
            home.get_by_text('数据分析', exact=True).click()
        page = opening.value

        def click(text):
            page.get_by_text(text, exact=True).filter(visible=True).first.click()

        def shot(name):
            page.wait_for_timeout(300)
            page.screenshot(path=out / ('analysis-' + name + '.png'))
            assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')

        table = page.locator('.ac-table:visible tbody tr')
        expect(table).to_have_count(4)
        expect(page.locator('.ac-demo')).to_be_visible()
        shot('compare')
        page.get_by_label('能量零点').select_option(index=1)
        expect(table.first).to_contain_text('-34.4500')
        page.get_by_label('相对能单位').select_option('atom')
        expect(table.first).to_contain_text('-2.0265')
        with page.expect_download() as dl:
            click('导出 CSV')
        grid = list(csv.reader(dl.value.path().open(encoding='utf-8-sig')))
        assert len(grid) == 5 and grid[1][0] == '演示数据' and abs(float(grid[1][10]) + 34.45) < 1e-6
        with page.expect_download() as dl:
            click('导出 SVG')
        chart = ElementTree.parse(dl.value.path())
        assert '演示数据' in ''.join(chart.getroot().itertext())
        click('离子步能量')
        expect(page.locator('.ac-canvas polyline')).to_have_count(4)
        shot('history')
        page.locator('.ac-items input').first.uncheck()
        expect(table).to_have_count(3)
        click('扫描分析')
        expect(page.locator('.ac-limits')).to_contain_text('建议 400 eV')
        click('精确 1')
        expect(page.locator('.ac-limits')).to_contain_text('建议 450 eV')
        shot('scan')
        page.locator('.ac-items label').filter(has_text='KPOINTS').click()
        expect(page.locator('.ac-limits')).to_contain_text('建议 7×7×7')
        page.locator('.ac-items label').filter(has_text='位点初筛').click()
        expect(table.first).to_contain_text('-1.310000')
        page.locator('.ac-items label').filter(has_text='层数').click()
        expect(page.locator('.ac-limits')).to_contain_text('建议 6 层')
        page.locator('.ac-items label').filter(has_text='晶格扫描').click()
        expect(page.locator('.ac-stats')).to_contain_text('GPa', timeout=30000)
        shot('eos')
        click('表面热力学')
        expect(page.locator('.ph-spans button')).to_have_count(4)
        expect(page.locator('.ph-caption')).to_contain_text('FCC')
        shot('phase')
        page.locator('.ph-cuts button').nth(1).click()
        expect(page.locator('.ph-grid .ac-good')).to_have_count(2)
        with page.expect_download() as dl:
            click('导出 CSV')
        phase_data = list(csv.reader(dl.value.path().open(encoding='utf-8-sig')))
        assert len(phase_data) == 7 and phase_data[-1][2] == '元素参考' and phase_data[1][0] == '演示数据'
        with page.expect_download() as dl:
            click('导出 SVG')
        assert '演示数据' in ''.join(ElementTree.parse(dl.value.path()).getroot().itertext())
        page.get_by_label('受影响面数').select_option('2')
        expect(page.locator('.ph-main')).to_have_count(0)
        click('计算表面相图')
        expect(page.locator('.ph-grid .ac-stats')).to_contain_text('等效双面')
        page.set_viewport_size(dict(width=390, height=844))
        shot('phase-mobile')
        page.get_by_label('元素参考能 μ₀').select_option('manual')
        page.get_by_label('μ₀ (eV/atom)').fill('-4.8')
        page.get_by_label('参考能来源', exact=True).fill('测试参考')
        click('计算表面相图')
        expect(page.locator('.ph-grid .ac-origin')).to_contain_text('测试参考')
        click('构型与扫描')
        expect(page.locator('.ac-stats:visible')).to_contain_text('GPa')
        click('表面热力学')
        expect(page.locator('.ac-origin:visible')).to_contain_text('测试参考')
        click('构型与扫描')
        page.set_viewport_size(dict(width=390, height=844))
        shot('mobile')
        page.set_viewport_size(dict(width=1440, height=940))
        page.get_by_label('工作目录', exact=True).select_option(space)
        expect(page.locator('.ac-demo')).to_have_count(0)
        expect(table).to_have_count(1)
        click('表面热力学')
        expect(page.locator('.ph-guide')).to_contain_text('可选 0 条')
        expect(page.locator('.ph-main')).to_have_count(0)
        click('构型与扫描')
        expect(table).to_have_count(1)
        page.locator('.ac-items label').filter(has_text='异常退出').locator('input').check()
        expect(table).to_have_count(2)
        expect(page.locator('.ac-table')).to_contain_text('LSF EXIT')
        click('扫描分析')
        expect(table).to_have_count(3)
        expect(table.nth(1)).to_contain_text('LSF RUN')
        table.nth(1).click()
        with ctx.expect_page() as opened:
            click('查看计算记录')
        task = opened.value
        expect(task.get_by_label('查看测试点')).to_have_value('1')
        task.locator('.ant-modal:visible .ant-modal-close').click()
        with ctx.expect_page() as opened:
            task.get_by_text('作业管理', exact=True).click()
        jobs = opened.value
        jobs.get_by_label('搜索作业').fill('7311')
        expect(jobs.locator('.jc-side')).to_contain_text('350 eV')
        with ctx.expect_page() as opened:
            jobs.get_by_text('分析结果', exact=True).click()
        expect(opened.value.locator('.ac-pick')).to_contain_text('350')
        assert not actions and not errors, errors
        print('Analysis center browser tests passed')
        browser.close()


if __name__ == '__main__':
    serve(verify)
