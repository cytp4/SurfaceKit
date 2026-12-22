"""Headless local UI QA against an already running workbench (no external data)."""
from pathlib import Path
import argparse
import json
import shutil
import httpx
from playwright.sync_api import sync_playwright


def main():
    p=argparse.ArgumentParser();p.add_argument('--url',default='http://127.0.0.1:8765');p.add_argument('--token',required=True)
    p.add_argument('--output',default='diagnostics_20261111/web_browser');args=p.parse_args()
    root=Path(__file__).resolve().parents[1];output=(root/args.output).resolve();output.mkdir(parents=True,exist_ok=True)
    source=root/'0921-test/POSCAR'
    if not source.exists():source=root/'docs/examples/surface06_v0.1.54/source_POSCAR'
    demo=output/'Au111';demo.mkdir(exist_ok=True);shutil.copy2(source,demo/'POSCAR')
    with httpx.Client(base_url=args.url,headers={'Authorization':'Bearer '+args.token},trust_env=False) as client:
        response=client.post('/api/projects',json={'name':'Au(111) · 表面重构研究','root':str(demo)});response.raise_for_status()
    with sync_playwright() as playwright:
        browser=playwright.chromium.launch(executable_path='C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',
            headless=True,args=['--use-angle=swiftshader','--enable-unsafe-swiftshader'])
        page=browser.new_page(viewport={'width':1600,'height':1100},device_scale_factor=1)
        errors=[];page.on('pageerror',lambda error:errors.append(str(error)))
        page.goto(args.url+'/#token='+args.token);page.get_by_text('项目文件',exact=False).wait_for()
        page.get_by_role('button',name='POSCAR').click();page.locator('canvas').wait_for();page.wait_for_timeout(1200)
        shots=root/'docs'/'web_workbench';shots.mkdir(exist_ok=True)
        page.screenshot(path=str(shots/'workbench.png'),full_page=True)
        page.locator('.nav-item').filter(has_text='体相工作流').click()
        page.get_by_role('button',name='运行操作').click()
        page.get_by_text('已完成',exact=True).first.wait_for(timeout=45000)
        page.locator('.nav-item').filter(has_text='表面工作流').click()
        page.set_viewport_size({'width':790,'height':1050});page.screenshot(path=str(shots/'workbench_compact.png'),full_page=True)
        assert not errors,errors
        report={'browser':'Microsoft Edge headless','errors':errors,'structure_canvas':True,
                'real_bulk_analysis_from_button':'passed','screenshots':[str(shots/'workbench.png'),str(shots/'workbench_compact.png')]}
        (output/'verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
        browser.close()


if __name__=='__main__':main()
