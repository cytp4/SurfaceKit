"""Isolated real Edge acceptance for the integrated WEAS/ASE workspace."""
from __future__ import annotations
import hashlib
import json
import re
from pathlib import Path
import shutil
import socket
import sys
import threading
import time
import uuid

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import httpx
import uvicorn
from playwright.sync_api import sync_playwright
from surface_workflow.web.app import create_app
from surface_workflow.web import tasks
from surface_workflow.web.editor_backend.poscar import PoscarDocument


def main():
    root=Path(__file__).resolve().parents[1]
    output=root/'diagnostics_20261125/editor/browser';output.mkdir(parents=True,exist_ok=True)
    project_root=output/'project';project_root.mkdir(exist_ok=True)
    shutil.copy2(root/'0921-test/POSCAR',project_root/'POSCAR')
    shutil.copy2(root/'tests/fixtures/editor/POSCAR-Si111',project_root/'Si.vasp')
    from ase.build import fcc111
    from ase.io import write
    if not (project_root/'Large.vasp').exists():write(project_root/'Large.vasp',fcc111('Au',size=(30,30,6),vacuum=12),format='vasp',direct=True)
    write(project_root/'cell.cif',fcc111('Au',size=(2,2,3),vacuum=12),format='cif')
    sock=socket.socket();sock.bind(('127.0.0.1',0));port=sock.getsockname()[1]
    app=create_app(output/'state','isolated-browser-test')
    # Each QA run has its own ephemeral editor sessions and persisted project.
    project=app.state.store.put('project',{'name':'WEAS 编辑验收','root':str(project_root)},id='editor-browser')
    mp_dir=project_root/'download'/'Cu_only'
    mp_dir.mkdir(parents=True,exist_ok=True)
    for i in range(6):
        (mp_dir/f'POSCAR_Cu_{i}').write_text('Cu\n1\n4 0 0\n0 4 0\n0 0 4\nCu\n1\nDirect\n0 0 0\n')
    batch='e'*32
    task=tasks.task_root(project_root)/batch
    task.mkdir(exist_ok=True)
    tasks.atomic(task/'status.json',{'operation':'mp_download','status':'succeeded','id':batch,'created':time.time()})
    tasks.atomic(task/'result.json',{'output_dir':str(mp_dir.parent),'elements':['Cu']})
    server=uvicorn.Server(uvicorn.Config(app,log_level='warning',access_log=False))
    thread=threading.Thread(target=lambda:server.run(sockets=[sock]),daemon=True);thread.start()
    url=f'http://127.0.0.1:{port}'
    errors=[];failed_assets=[];measurements={}
    try:
        while not server.started:time.sleep(.05)
        with sync_playwright() as p:
            browser=p.chromium.launch(executable_path='C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',headless=True,
                args=['--use-angle=swiftshader','--enable-unsafe-swiftshader','--enable-precise-memory-info'])
            page=browser.new_page(viewport={'width':1800,'height':1300},accept_downloads=True)
            page.on('pageerror',lambda e:errors.append(str(e)))
            page.on('response',lambda r:failed_assets.append(r.url) if '/structure-editor/' in r.url and r.status>=400 else None)
            page.add_init_script('localStorage.setItem("surfacekit.assistant.view",'+json.dumps(json.dumps({'project_id':project['id'],'group':'04'}))+');')
            page.goto(url+'/#token=isolated-browser-test');page.locator('.nav-item').first.wait_for()

            def open_file(name):
                page.locator('.path-input input, input.path-input').fill('.')
                page.locator('.path-input input, input.path-input').press('Enter')
                page.locator('.file-row').filter(has_text=name).first.click()
                page.get_by_role('tab',name='编辑结构',exact=True).wait_for()

            def edit():
                started=time.perf_counter();page.get_by_role('tab',name='编辑结构',exact=True).click()
                frame=page.frame_locator('iframe[title="SurfaceKit WEAS ASE 结构编辑器"]')
                try:
                    frame.locator('#metric-atoms').filter(has_text=re.compile(r'\d')).wait_for(timeout=30000)
                except Exception:
                    page.screenshot(path=str(output/'failure.png'),full_page=True)
                    print({'page':page.locator('body').inner_text()[-1800:],'drafts':[s.source for s in app.state.structure_editors.sessions.values()],'errors':errors},flush=True)
                    raise
                frame.frame_locator('#viewer').locator('#loading').wait_for(state='hidden',timeout=90000)
                measurements['last_open_seconds']=round(time.perf_counter()-started,3)
                return frame

            open_file('POSCAR')
            page.locator('.operation-select').click()
            page.locator('.ant-select-dropdown:visible').get_by_title('压缩双三角形与三空带',exact=True).click()
            page.locator('input#center_atom').fill('1')
            frame=edit()
            assert page.locator('canvas').count()==0,'Old preview WebGL scene was retained'
            assert frame.locator('#metric-atoms').inner_text()=='333'
            frame.locator('#export-btn').click()
            frame.locator('#show-diff').click()
            assert '逐字节' in frame.locator('#export-text').inner_text()
            with page.expect_download() as download:frame.locator('#download-poscar').click()
            assert Path(download.value.path()).read_bytes()==(project_root/'POSCAR').read_bytes()
            frame.locator('#export-dialog .close-dialog').click()
            frame.locator('#indices').fill('1');frame.locator('#select-indices').click()
            frame.get_by_role('button',name='编辑',exact=True).click()
            frame.locator('#replace-element').fill('Pt');frame.locator('#replace-btn').click()
            frame.locator('#edit-count').filter(has_text='1 步').wait_for()
            frame.get_by_role('button',name='选择',exact=True).click()
            frame.locator('#indices').fill('2');frame.locator('#select-indices').click()
            frame.get_by_role('button',name='编辑',exact=True).click();frame.locator('#delete-btn').click()
            frame.locator('#metric-atoms').filter(has_text='332').wait_for()
            frame.locator('#export-btn').click();frame.locator('#show-diff').click()
            assert 'Pt' in frame.locator('#export-text').inner_text()
            target='edits-'+uuid.uuid4().hex[:8]+'/POSCAR'
            frame.locator('#save-target').fill(target)
            with page.expect_response(lambda r:'/structure-editor/save' in r.url) as saved:frame.locator('#save-to-project').click()
            assert saved.value.ok,saved.value.text()
            page.locator('.file-selected').filter(has_text='POSCAR').wait_for()
            edit()
            assert page.locator('input#center_atom').input_value()=='332'
            page.get_by_role('button',name='使用选中文件作为输入',exact=False).click()
            assert page.locator('input#poscar').input_value()==target
            data=(project_root/target).read_bytes();doc=PoscarDocument(data,'POSCAR')
            assert doc.export()[1]['counts']==[331,1]
            assert (project_root/'POSCAR').read_bytes()==(root/'0921-test/POSCAR').read_bytes()
            page.reload();page.locator('.nav-item').first.wait_for();page.locator('.file-row').filter(has_text=target.split('/')[0]).click()
            page.locator('.file-row').filter(has_text='POSCAR').first.click()
            edit()

            open_file('Si.vasp');frame=edit()
            frame.get_by_role('button',name='钝化',exact=True).click()
            frame.locator('#pass-source').select_option('top');frame.locator('#pass-direction').select_option('tetrahedral')
            frame.locator('#pass-preview-btn').click();frame.locator('#preview-info').filter(has_text='候选原子 9').wait_for()
            assert frame.locator('#metric-atoms').inner_text()=='27'
            frame.locator('#pass-apply').click();frame.locator('#metric-atoms').filter(has_text='36').wait_for()
            frame.locator('#undo').click();frame.locator('#metric-atoms').filter(has_text='27').wait_for()
            frame.locator('#export-btn').click();frame.locator('#show-diff').click()
            assert '逐字节' in frame.locator('#export-text').inner_text()
            frame.locator('#export-dialog .close-dialog').click()
            page.screenshot(path=str(output/'si-passivation.png'),full_page=True)
            page.get_by_role('tab',name='文件查看',exact=True).click()

            open_file('Large.vasp');frame=edit()
            measurements['large_open_seconds']=measurements['last_open_seconds']
            assert frame.locator('#metric-atoms').inner_text().replace(',','')=='5400'
            assert frame.locator('#metric-bonds').inner_text()=='0'
            frame.locator('#indices').fill('1-100');started=time.perf_counter();frame.locator('#select-indices').click()
            frame.locator('#metric-selected').filter(has_text='100').wait_for()
            measurements['large_selection_seconds']=round(time.perf_counter()-started,3)
            inner=next(f for f in page.frames if f.url.endswith('editor-frame.html'))
            measurements['large_js_heap_bytes']=inner.evaluate('performance.memory?.usedJSHeapSize||0')
            measurements['large_render_status']=frame.locator('#render-status').inner_text()
            page.screenshot(path=str(output/'large-5400.png'),full_page=True)
            page.get_by_role('tab',name='文件查看',exact=True).click();assert page.locator('iframe').count()==0
            open_file('cell.cif');page.get_by_role('tab',name='编辑结构',exact=True).click()
            page.locator('canvas').wait_for()
            assert page.get_by_role('tab',name='结构预览',exact=True).count()==0
            page.locator('.nav-item').filter(has_text='结构输入').click()
            page.locator('.file-row').filter(has_text='POSCAR_Cu_0').click()
            page.locator('.file-row').filter(has_text='POSCAR_Cu_5').click()
            frame=edit()
            frame.locator('#structure-title').filter(has_text='POSCAR_Cu_5').wait_for()
            assert frame.locator('#metric-atoms').inner_text()=='1'
            assert page.locator('.file-row').filter(has_text='POSCAR_Cu_0').is_visible()
            frame.locator('#cell-kind').filter(has_text='原胞').wait_for()
            frame.locator('#repeat-c').fill('2')
            frame.locator('#repeat-form button[type=submit]').click()
            frame.locator('#view-label').filter(has_text='1 × 1 × 2').wait_for()
            frame.get_by_role('button',name='2×2×1',exact=True).click()
            frame.locator('#view-label').filter(has_text='2 × 2 × 1').wait_for()
            inner=next(f for f in page.frames if f.url.endswith('editor-frame.html'))
            camera_before=inner.evaluate('window.__editorViewer.v.tjs.camera.position.toArray()')
            frame.locator('#rotate-view').click()
            real_canvas=frame.frame_locator('#viewer').locator('canvas').first
            real_canvas.scroll_into_view_if_needed()
            box=real_canvas.bounding_box()
            x,y=box['x']+box['width']*.5,box['y']+box['height']*.55
            page.mouse.move(x,y)
            page.mouse.down()
            page.mouse.move(x+85,y-32,steps=8)
            page.mouse.up()
            assert inner.evaluate('window.__editorViewer.v.tjs.camera.position.toArray()')!=camera_before
            frame.locator('#open-bz').click()
            zone=frame.locator('#bz-view canvas')
            zone.wait_for()
            before=zone.screenshot()
            box=zone.bounding_box()
            x,y=box['x']+box['width']*.5,box['y']+box['height']*.55
            page.mouse.move(x,y)
            page.mouse.down()
            page.mouse.move(x+86,y+39,steps=8)
            page.mouse.up()
            assert zone.screenshot()!=before
            frame.locator('#bz-status').filter(has_text='Å⁻³').wait_for()
            assert frame.locator('#bz-basis option').count()==1
            assert frame.locator('#bz-basis').input_value()=='primitive'
            frame.get_by_role('button',name='关闭布里渊区',exact=True).click()
            assert frame.locator('#metric-revision').inner_text()=='0'
            frame.locator('#export-btn').click()
            dest='inputs/bulk/'+uuid.uuid4().hex+'/POSCAR'
            frame.locator('#save-target').fill(dest)
            with page.expect_response(lambda r:'/structure-editor/save' in r.url) as saved:
                frame.locator('#save-to-project').click()
            assert saved.value.ok
            page.locator('.file-selected').filter(has_text='POSCAR').wait_for()
            assert (project_root/dest).read_bytes()==(mp_dir/'POSCAR_Cu_5').read_bytes()
            assert not errors,errors
            assert not failed_assets,failed_assets
            report={'local_click_flow':'passed','au_roundtrip_bytes':'passed','au_332_groups':[331,1],
                'center_atom_after_regroup':332,'si_tetrahedral_atoms':[27,36,27],
                'large_atoms':5400,'measurements':measurements,'preview_and_frame_disposal':'passed',
                'cif_preview_retained':True,'rotation_supercell_and_brillouin_zone':'passed',
                'browser_errors':errors,'failed_assets':failed_assets}
            (output/'verification.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
            print(json.dumps(report,indent=2,ensure_ascii=True));browser.close()
    finally:
        server.should_exit=True;thread.join(timeout=10);sock.close()


if __name__=='__main__':main()
