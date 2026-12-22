"""Exercise the standalone desk with a disposable gateway and simulated project."""
from pathlib import Path

from playwright.sync_api import expect, sync_playwright
from .verify_job_center import main as serve


def exercise(page, ctx):
    out = Path('build/checks')
    out.mkdir(exist_ok=True, parents=True)
    with ctx.expect_page() as opened:
        page.get_by_text('结构工作台', exact=True).click()
    desk = opened.value
    desk.set_default_timeout(12000)
    errors = []
    desk.on('pageerror', lambda e: errors.append(str(e)))
    desk.on('response', lambda r: print('HTTP', r.status, r.url.split('?')[0]) if r.status >= 400 else None)

    def click(label):
        desk.get_by_text(label, exact=True).click()

    def capture(name):
        desk.wait_for_timeout(300)
        desk.screenshot(path=out / ('desk-' + name + '.png'))
        assert desk.evaluate('document.documentElement.scrollWidth <= innerWidth')

    try:
        expect(desk.locator('.crystal-caption')).to_contain_text('Fm-3m', timeout=25000)
        a = desk.get_by_label('晶格常数 a', exact=True)
        expect(a).to_have_value('4.09')
        frame = desk.frame_locator('iframe').first
        expect(frame.locator('#render-status')).to_contain_text('4 个框内原子',timeout=25000)
        expect(frame.frame_locator('#viewer').locator('canvas').first).to_be_visible()
        expect(desk.locator('.crystal-caption')).to_contain_text('另显 10 个周期像')
        capture('initial')
        frame.locator('#desk-images').click()
        expect(desk.locator('.crystal-caption')).not_to_contain_text('周期像')
        frame.locator('#desk-images').click()
        expect(desk.locator('.crystal-caption')).to_contain_text('另显 10 个周期像')
        desk.locator('.site-tree summary').first.click()
        desk.locator('.site-tree button').first.click()
        expect(frame.locator('#metric-selected')).to_have_text('1')
        click('选择')
        expect(frame.locator('#panel-selection')).to_be_visible()
        frame.locator('#panel-selection summary').first.click()
        frame.locator('#select-all').click()
        expect(desk.locator('.site-tree button[aria-pressed=true]')).to_have_count(4)
        frame.locator('#select-clear').click()
        click('原始结构')
        desk.get_by_label('晶体类型').select_option('custom')
        desk.get_by_label('晶胞输入').select_option('parameters')
        desk.get_by_label('晶胞 γ').fill('120')
        desk.get_by_label('原子 1 元素').fill('P')
        click('预览结构')
        expect(desk.locator('.cell-values')).to_contain_text('120 °')
        assert desk.locator('.site-list').bounding_box()['height'] >= 24
        capture('cell')
        desk.get_by_label('晶体类型').select_option('fcc')
        a.fill('4.17')
        desk.get_by_label('元素符号').fill('Ti')
        expect(a).to_have_value('4.17')
        expect(desk.locator('.ref-warning')).to_be_visible()
        click('切换并采用')
        expect(desk.get_by_label('晶格常数 c', exact=True)).not_to_have_value('')
        click('预览结构')
        expect(desk.locator('.crystal-caption')).to_contain_text('2 个原子')
        desk.get_by_label('元素符号').fill('Ag')
        click('切换并采用')
        expect(a).to_have_value('4.09')
        desk.get_by_label('晶格常数 a', exact=True).fill('4.10')
        click('预览结构')
        expect(desk.locator('.crystal-caption')).to_contain_text('Fm-3m', timeout=25000)
        capture('preview')
        frame = desk.frame_locator('iframe').first
        expect(frame.locator('#render-status')).to_contain_text('4 个框内原子',timeout=25000)
        original = desk.locator('iframe').first.get_attribute('src')
        click('编辑')
        expect(frame.locator('#panel-edit')).to_be_visible()
        frame.locator('summary').filter(has_text='添加原子').click()
        frame.locator('#add-element').fill('P')
        frame.locator('#add-mode').select_option('direct')
        for axis in 'xyz':
            frame.locator('#add-'+axis).fill('0.5')
        frame.locator('#add-btn').click()
        toolbar = desk.locator('.crystal-caption')
        expect(toolbar).to_contain_text('5 个原子')
        expect(toolbar).to_contain_text('有未保存修改')
        click('返回建模')
        expect(desk.get_by_label('元素符号')).to_be_visible()
        expect(desk.locator('.site-tree')).to_contain_text('P × 1')
        click('示例结构')
        click('Ag 体相 · FCC')
        click('切换到预览结构')
        desk.locator('.ant-modal:visible').locator('.ant-btn-default').click()
        expect(toolbar).to_contain_text('5 个原子')
        for name, tab in [('晶胞','crystal'), ('显示','display'), ('钝化','passivation'), ('编辑','edit')]:
            click(name)
            expect(frame.locator('#panel-' + tab)).to_be_visible()
        assert desk.locator('iframe').first.get_attribute('src') == original
        expect(frame.locator('#add-element')).to_have_value('P')
        desk.get_by_role('button', name='收起功能栏').click()
        expect(frame.locator('.controls')).not_to_be_visible()
        desk.get_by_role('button', name='展开功能栏').click()
        expect(frame.locator('#panel-edit')).to_be_visible()
        frame.get_by_role('button',name='最大化',exact=True).click()
        expect(desk.locator('iframe.canvas-expanded')).to_have_count(1)
        frame.get_by_role('button',name='退出最大化',exact=True).click()
        expect(desk.locator('iframe.canvas-expanded')).to_have_count(0)
        frame.locator('#undo').click()
        expect(toolbar).to_contain_text('4 个原子')
        frame.locator('#redo').click()
        expect(toolbar).to_contain_text('5 个原子')
        expect(frame.locator('#add-preview')).to_contain_text('此位置已有 P 原子')
        expect(frame.locator('#add-btn')).to_be_disabled()
        capture('edit')
        frame.locator('#add-x').fill('0.25')
        expect(frame.locator('#add-btn')).to_be_enabled()
        frame.locator('summary').filter(has_text='添加原子').click()
        frame.locator('#export-btn').click()
        with desk.expect_download() as download:
            frame.locator('#download-poscar').click()
        from surface_workflow.web.research_bulk import read_cell
        _, cell = read_cell(download.value.path().read_bytes())
        assert len(cell)==5 and cell[-1].specie.symbol=='P'
        frame.locator('#export-dialog .close-dialog').click()
        click('存入个人材料库')
        modal = desk.locator('.ant-modal:visible')
        modal.get_by_label('材料名称').fill('Ag + P 编辑副本')
        modal.locator('.ant-btn-primary').click()
        expect(modal).to_have_count(0)
        root = page.url.split('?')[0]+'api/studio/offline'
        assert ctx.request.post(root,data={'action':'list'}).json()['records']==[]
        click('新建研究任务')
        modal.get_by_label('新课题名称').fill('结构工作台验收')
        with ctx.expect_page() as created:
            modal.locator('.ant-btn-primary').click()
        task=created.value
        expect(task.locator('.latest')).to_contain_text('5 个原子',timeout=20000)
        expect(task.locator('.latest')).to_contain_text('V1')
        click('个人材料库')
        click('Ag + P 编辑副本')
        click('切换到预览结构')
        expect(desk.locator('iframe').first).not_to_have_attribute('src',original)
        expect(desk.locator('.crystal-caption')).to_contain_text('5 个原子')
        expect(frame.locator('#metric-atoms')).to_have_text('5')
        click('示例结构')
        click('Ag 体相 · FCC')
        expect(desk.locator('.crystal-caption')).to_contain_text('4 个原子')
        expect(frame.locator('#metric-atoms')).to_have_text('4')
        with ctx.expect_page() as copy:
            task.get_by_text('独立编辑 ↗').first.click()
        expect(copy.value.locator('.crystal-caption')).to_contain_text('5 个原子')
        expect(copy.value.frame_locator('iframe').first.locator('#metric-atoms')).to_have_text('5')
        assert not errors, errors
        print('Standalone build, edit, export, library and independent V1 verified')
    except Exception:
        print(errors)
        capture('error')
        raise


def verify(port, token, space, actions):
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome')
        ctx = browser.new_context(viewport={'width':1280,'height':800})
        page=ctx.new_page()
        origin=f'http://127.0.0.1:{port}/'
        page.goto(origin+'#token='+token)
        exercise(page,ctx)
        remote=ctx.new_page()
        remote.goto(origin+'?structures=1&space='+space)
        remote.get_by_text('示例结构',exact=True).click()
        remote.get_by_text('Ag 体相 · FCC',exact=True).click()
        expect(remote.frame_locator('iframe').first.locator('#metric-atoms')).to_have_text('4',timeout=15000)
        assert not actions
        browser.close()
        print('Simulated remote desk verified')


if __name__=='__main__':
    serve(verify)
