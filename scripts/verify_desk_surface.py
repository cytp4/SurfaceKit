"""Surface builder and single adsorbate in an isolated Chrome session."""
from pathlib import Path

from playwright.sync_api import expect, sync_playwright
from .verify_job_center import main as serve


def verify(port, token, space, actions):
    out = Path('build/checks')
    out.mkdir(exist_ok=True, parents=True)
    origin = f'http://127.0.0.1:{port}/'
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome')
        ctx = browser.new_context(viewport=dict(width=1280, height=800))
        ctx.set_default_timeout(12000)
        errors = []
        page = ctx.new_page()
        page.on('pageerror', lambda e: errors.append(str(e)))
        page.on('response',lambda r: print('HTTP',r.status,r.url.split('?')[0]) if r.status>=400 else None)

        def click(label):
            page.get_by_text(label, exact=True).first.click()

        def capture(name):
            page.wait_for_timeout(220)
            page.screenshot(path=out / ('surface-desk-' + name + '.png'))
            assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')

        try:
            page.goto(origin+'?structures=1&space=offline#token='+token)
            badge = page.locator('.surface-kind')
            expect(badge).to_contain_text('体相',timeout=20000)
            click('构建 Slab')
            click('生成 Slab')
            expect(badge).to_contain_text('3 层 · 真空 12 Å',timeout=15000)
            expect(page.locator('.surface-note')).to_contain_text('固定 4 个原子')
            expect(page.frame_locator('iframe').first.locator('#render-status')).to_contain_text('12 个框内原子')
            capture('slab')
            click('在此表面添加吸附')
            click('推荐吸附位点')
            choices = page.locator('.surface-candidates button')
            expect(choices).to_have_count(4,timeout=15000)
            view=page.frame_locator('iframe').first.frame_locator('#viewer')
            markers = view.locator('.desk-marker')
            expect(markers).to_have_count(4)
            capture('choices')
            markers.first.click()
            expect(badge).to_contain_text('吸附结构 · 3 层')
            choices.filter(has_text='FCC').click()
            expect(choices.filter(has_text='FCC')).to_have_attribute('aria-pressed', 'true')
            expect(page.locator('.crystal-caption')).to_contain_text('13 个原子')
            expect(page.frame_locator('iframe').first.locator('#render-status')).to_contain_text('13 个框内原子')
            capture('ads')
            click('恢复清洁表面')
            expect(page.locator('.crystal-caption')).to_contain_text('12 个原子')
            choices.filter(has_text='HCP').click()
            expect(badge).to_contain_text('吸附结构 · 3 层')
            click('编辑')
            frame=page.frame_locator('iframe').first
            expect(frame.locator('#metric-atoms')).to_have_text('13',timeout=20000)
            click('返回建模')
            expect(choices.filter(has_text='HCP')).to_have_attribute('aria-pressed','true')
            expect(frame.locator('#metric-atoms')).to_have_text('13')
            click('新建研究任务')
            modal=page.locator('.ant-modal:visible')
            modal.get_by_label('新课题名称').fill('P on Ag')
            with ctx.expect_page() as opened:
                modal.locator('.ant-btn-primary').click()
            expect(opened.value.locator('.latest')).to_contain_text('13 个原子',timeout=15000)
            page.goto(origin+'?structures=1&space='+space+'&kind=sample&id=ag111')
            expect(badge).to_contain_text('4 层')
            click('调整层数')
            click('预览减层结果')
            expect(badge).to_contain_text('3 层')
            expect(page.locator('.crystal-caption')).to_contain_text('48 个原子')
            click('吸附位点')
            click('推荐吸附位点')
            expect(choices).to_have_count(4)
            page.set_viewport_size(dict(width=390,height=844))
            capture('mobile')
            assert not actions and not errors, errors
            print('Ag(111) cut, single P sites, V1 and remote trim verified')
        except Exception:
            print(errors)
            capture('error')
            raise
        finally:
            browser.close()


if __name__ == '__main__':
    serve(verify)
