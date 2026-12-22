"""Isolated Chrome checks with generated CIF and a simulated Materials Project client."""

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from playwright.sync_api import expect, sync_playwright
from surface_workflow.web.research import _sample
from surface_workflow.web.research_bulk import read_cell
from .verify_job_center import main as serve


def verify(port, token, space, actions):
    out = Path('build/checks')
    out.mkdir(exist_ok=True, parents=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome')
        ctx = browser.new_context(viewport=dict(width=1440, height=900))
        ctx.set_default_timeout(10000)
        errors = []

        def watch(p):
            p.on('pageerror', lambda e: errors.append(str(e)))
            p.on(
                'response',
                lambda r: errors.append((r.status, r.url.split('?')[0])) if r.status >= 400 else None,
            )

        ctx.on('page', watch)
        home = ctx.new_page()
        home.goto(f'http://127.0.0.1:{port}/?space=offline#token=' + token)
        with ctx.expect_page() as opening:
            home.get_by_text('材料库', exact=True).click()
        page = opening.value

        def snap(name):
            page.wait_for_timeout(280)
            page.screenshot(path=out / ('materials-' + name + '.png'))
            assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')

        def click(text):
            page.get_by_text(text, exact=True).first.click()

        expect(page.locator('.ml-view svg[role=img] g')).to_have_count(65)
        snap('overview')
        click('侧视')
        click('存入个人库')
        page.get_by_label('材料名称', exact=True).fill('Ag 基底 + P')
        page.locator('.ant-modal .ant-btn-primary').click()
        expect(page.locator('.ml-top')).to_contain_text('Ag 基底 + P')
        page.get_by_label('取消收藏 Ag 基底 + P').click()
        expect(page.get_by_label('收藏 Ag 基底 + P', exact=True)).to_be_visible()
        click('新建研究任务')
        page.get_by_label('新课题名称', exact=True).fill('独立材料测试')
        with ctx.expect_page() as new:
            page.locator('.ant-modal .ant-btn-primary').click()
        task = new.value
        expect(task.locator('.latest')).to_contain_text('材料库')
        with ctx.expect_page() as opened:
            task.get_by_text('存入材料库 ↗', exact=True).first.click()
        expect(opened.value.locator('.ml-top')).to_contain_text('V1')
        expect(opened.value.locator('.ml-view svg[role=img] g')).to_have_count(65)
        click('本机文件')
        from pymatgen.io.cif import CifWriter

        cif = str(CifWriter(read_cell(_sample('ag_bulk'))[1])).encode()
        page.get_by_label('本机结构文件').set_input_files(
            dict(name='Ag.cif', mimeType='text/plain', buffer=cif)
        )
        expect(page.locator('.ml-top')).to_contain_text('CIF 转换')
        expect(page.locator('.ml-info')).to_contain_text('225')
        snap('cif')
        page.get_by_label('工作目录', exact=True).select_option(space)
        click('服务器文件')
        page.locator('.pick-list').get_by_text('POSCAR', exact=True).click()
        expect(page.locator('.ml-top')).to_contain_text('Ag4')
        expect(page.locator('.ml-info')).to_contain_text('250 eV')
        click('公共材料库')
        page.get_by_label('检索材料', exact=True).fill('Ag')
        click('在线检索')
        expect(page.locator('.ml-top')).to_contain_text('mp-12345')
        snap('search')
        click('新建研究任务')
        with ctx.expect_page() as new:
            page.locator('.ant-modal .ant-btn-primary').click()
        expect(new.value.locator('.latest')).to_contain_text('mp-12345')
        click('个人材料库')
        click('从研究版本选取')
        expect(page.locator('.ml-top')).to_contain_text('V1')
        page.set_viewport_size(dict(width=390, height=844))
        snap('mobile')
        page.set_viewport_size(dict(width=1280, height=800))
        page.goto(f'http://127.0.0.1:{port}/?structures=1&space=offline')
        click('Materials Project')
        click('MP 密钥')
        expect(page.locator('.ant-modal:visible')).to_contain_text('本机工作区未设置')
        page.locator('.ant-modal:visible .ant-modal-close').click()
        page.get_by_label('检索材料', exact=True).fill('Ag')
        click('在线检索')
        expect(page.locator('.crystal-caption')).to_contain_text('mp-12345')
        snap('desk')
        page.set_viewport_size(dict(width=390, height=844))
        snap('desk-mobile')
        page.set_viewport_size(dict(width=1280, height=800))
        expect(page.frame_locator('iframe').first.locator('#metric-atoms')).to_have_text('4',timeout=15000)
        assert not actions and not errors, errors
        print('Materials browser tests passed')
        browser.close()


if __name__ == '__main__':
    with patch(
        'surface_workflow.web.materials._mp_docs',
        return_value=[
            SimpleNamespace(
                material_id='mp-12345',
                formula_pretty='Ag',
                nsites=4,
                energy_above_hull=0.0,
                structure=read_cell(_sample('ag_bulk'))[1],
            )
        ],
    ):
        serve(verify)
