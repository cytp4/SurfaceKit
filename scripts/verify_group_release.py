"""Launch the unpacked desktop app with isolated user data. No real SSH requests."""

import argparse
import hashlib
import struct
from pathlib import Path
import os
import signal
import socket
import subprocess
import tempfile
from contextlib import contextmanager
from urllib.request import urlopen
from urllib.error import HTTPError
from playwright.sync_api import sync_playwright, expect

BOOT = """
import sys,webbrowser
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import launch
launch.HOME=Path(sys.argv[2])
launch.PORT=int(sys.argv[3])
webbrowser.open=lambda url: print('READY='+url,flush=True) or True
raise SystemExit(launch.run(False))
"""


@contextmanager
def gateway(release, python, user):
    user.mkdir(exist_ok=True)
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    p = subprocess.Popen(
        [python, "-IB", "-c", BOOT, release, user, str(port)],
        stdout=subprocess.PIPE,
        text=True,
        cwd=release,
        env={
            **os.environ,
            "MPLCONFIGDIR": str(user / "mpl"),
            "PYTHON_KEYRING_BACKEND": "keyring.backends.null.Keyring",
        },
    )
    try:
        for line in p.stdout:
            if line.startswith("READY="):
                url = line.strip()[6:]
                assert url.startswith(f"http://127.0.0.1:{port}/#token=")
                break
        else:
            raise RuntimeError("Gateway failed to open")
        try:
            urlopen(url.split("#")[0] + "api/projects", timeout=5)
        except HTTPError as e:
            assert e.code == 401
        else:
            raise AssertionError("Anonymous access to projects")
        yield url
    finally:
        if p.poll() is None:
            p.send_signal(signal.SIGINT)
        assert p.wait(timeout=15) == 0


def verify_structure_start(page, context):
    out = Path('build/checks')
    out.mkdir(exist_ok=True, parents=True)
    page.set_viewport_size({'width': 1280, 'height': 800})
    page.screenshot(path=out / 'first-task.png')
    page.get_by_text('从零建结构', exact=True).click()
    modal = page.locator('.ant-modal:visible')
    ok = modal.locator('.ant-btn-primary')
    preview = modal.get_by_text('预览结构', exact=True)
    modal.get_by_label('新课题名称').fill('从零建模测试')
    modal.get_by_label('元素符号').fill('Ag')
    modal.get_by_label('晶格常数 a', exact=True).fill('4.10')
    preview.click()
    expect(modal.locator('.crystal-caption')).to_contain_text('Fm-3m',timeout=30000)
    expect(modal.locator('.crystal-caption')).to_contain_text('4 个原子')
    expect(ok).to_be_enabled()
    modal.get_by_label('任务名称').fill('Ag 初始结构')
    page.wait_for_timeout(300)
    page.screenshot(path=out / 'crystal-fcc.png')
    with context.expect_page() as edit:
        modal.get_by_text('在结构工作台编辑', exact=True).click()
    desk=edit.value
    expect(desk.frame_locator('iframe').first.locator('#metric-atoms')).to_have_text('4',timeout=25000)
    desk.get_by_text('新建研究任务',exact=True).click()
    expect(desk.get_by_label('新课题名称')).to_have_value('从零建模测试')
    expect(desk.get_by_label('任务名称')).to_have_value('Ag 初始结构')
    desk.close()
    modal.get_by_label('晶格常数 a', exact=True).fill('4.11')
    expect(ok).to_be_disabled()
    expect(modal.locator('.crystal-caption')).to_have_count(0)
    modal.get_by_label('晶格常数 a', exact=True).fill('4.10')
    preview.click()
    with context.expect_page() as opened:
        ok.click()
    task = opened.value
    expect(task.locator('.latest')).to_contain_text('4 个原子',timeout=25000)
    expect(task.locator('.latest')).to_contain_text('从零建结构')
    expect(task.frame_locator('iframe').first.locator('#render-status')).to_contain_text('4 个框内原子',timeout=30000)
    page.get_by_text('添加任务', exact=True).click()
    modal.get_by_label('晶体类型').select_option('custom')
    modal.get_by_label('原子 1 元素').fill('Ag')
    modal.get_by_text('添加原子',exact=True).click()
    modal.get_by_label('原子 2 元素').fill('P')
    preview.click()
    expect(modal).to_contain_text('重合')
    expect(ok).to_be_disabled()
    for axis in 'xyz':
        modal.get_by_label('原子 2 '+axis).fill('0.5')
    preview.click()
    expect(modal.locator('.crystal-caption')).to_contain_text('AgP')
    expect(ok).to_be_in_viewport()
    page.screenshot(path=out / 'crystal-custom.png',full_page=True)
    modal.get_by_text('导入结构',exact=True).click()
    expect(ok).to_be_disabled()
    file = b'Ag cell\n1\n4 0 0\n0 4 0\n0 0 4\nAg\n1\nDirect\n0 0 0\n'
    modal.locator('input[type=file]').set_input_files(
        dict(name='POSCAR',mimeType='text/plain',buffer=file))
    preview.click()
    expect(modal.locator('.crystal-caption')).to_contain_text('1 个原子')
    page.screenshot(path=out / 'crystal-upload.png')
    with context.expect_page() as opened:
        ok.click()
    expect(opened.value.locator('.latest')).to_contain_text('1 个原子',timeout=25000)
    expect(task.locator('.latest')).to_contain_text('4 个原子')
    print('Crystal and import checks passed')


def verify(release, python):
    from .package_group import VERSION
    for line in (release / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        h, name = line.split("  ", 1)
        assert hashlib.sha256((release / name).read_bytes()).hexdigest() == h, name
    cmd = (release / "Start.cmd").read_bytes()
    assert b"\n" not in cmd.replace(b"\r\n", b"")
    assert b"chcp 65001" in cmd and b"pushd \"%~dp0\"" in cmd
    assert 'python -IB launch.py "tools\\windows-x64\\uv.exe"' in cmd.decode("utf-8")
    exe = (release / "tools/windows-x64/uv.exe").read_bytes()
    offset = struct.unpack_from("<I", exe, 60)[0]
    assert exe[:2] == b"MZ" and exe[offset:offset+6] == b"PE\x00\x00\x64\x86"
    for launcher in ["Start.cmd", "Start.command", "先读我.txt"]:
        assert VERSION in (release / launcher).read_text(encoding="utf-8-sig")
    with tempfile.TemporaryDirectory() as temp, sync_playwright() as pw:
        browser = pw.chromium.launch(channel="chrome")
        # A project and its child task each have their own card.
        for name, count in [("first", 0), ("second", 0), ("first", 2), ("second", 3), ("desk", 0)]:
            with gateway(release, python, Path(temp) / name) as url:
                context = browser.new_context(viewport={"width": 1440, "height": 900})
                page = context.new_page()
                page.goto(url)
                expect(page.locator(".sample")).to_have_count(3, timeout=25000)
                assert "#" not in page.url
                health = context.request.get(page.url + "api/health").json()
                assert health["studio_version"] == VERSION
                for endpoint in ["servers", "projects"]:
                    assert (
                        context.request.get(page.url + "api/" + endpoint).json() == []
                    )
                rows = context.request.post(
                    page.url + "api/studio/offline", data={"action": "list"}
                ).json()["records"]
                assert len(rows) == count
                if name == "second" and count:
                    tasks = [t["versions"][0] for t in rows if t["parent"]]
                    assert sorted(v["atoms"] for v in tasks) == [1, 4]
                    assert all(v["number"] == 1 for v in tasks)
                elif count:
                    project, task = sorted(rows, key=lambda r: bool(r["parent"]))
                    assert project["name"] == "P–Ag 组内验收"
                    assert task["name"] == "Ag(111)" and task["parent"] == project["id"]
                expect(page.locator(".r-card")).to_have_count(count)
                if name == "first" and not count:
                    page.get_by_text("新建课题", exact=True).first.click()
                    modal = page.locator(".ant-modal:visible")
                    modal.locator("input").first.fill("P–Ag 组内验收")
                    modal.locator(".ant-btn-primary").click()
                    page.get_by_text("添加任务", exact=True).click()
                    modal.get_by_text('测试模板与示例',exact=True).click()
                    modal.locator("input").first.fill("Ag(111)")
                    modal.get_by_label("示例结构").select_option("ag111")
                    with context.expect_page() as created:
                        modal.locator(".ant-btn-primary").click()
                    frame = created.value.frame_locator("iframe").first
                    expect(frame.locator("#render-status")).to_contain_text(
                        "64 个框内原子", timeout=30000
                    )
                    print("Ag(111) editor OK")
                if name == "desk":
                    from .verify_structure_desk import exercise
                    exercise(page, context)
                    with context.expect_page() as opened:
                        page.get_by_text("结构工作台", exact=True).click()
                    desk = opened.value
                    expect(desk.locator(".surface-kind")).to_contain_text("体相", timeout=20000)
                    for action in ["构建 Slab", "生成 Slab", "在此表面添加吸附", "推荐吸附位点"]:
                        desk.get_by_text(action, exact=True).first.click()
                    choices = desk.locator(".surface-candidates button")
                    expect(choices).to_have_count(4, timeout=20000)
                    for site in ["FCC", "HCP"]:
                        choice = choices.filter(has_text=site)
                        choice.click()
                        expect(choice).to_have_attribute("aria-pressed", "true")
                        expect(desk.locator(".crystal-caption")).to_contain_text("13 个原子")
                    desk.get_by_text("编辑", exact=True).first.click()
                    desk.get_by_text("返回建模", exact=True).first.click()
                    expect(choices.filter(has_text="HCP")).to_have_attribute("aria-pressed", "true")
                    expect(desk.frame_locator("iframe").first.locator("#metric-atoms")).to_have_text("13")
                    print("Three-layer Ag(111) + P and modeling panel return verified")
                if name == "second" and not count:
                    verify_structure_start(page, context)
                if count and name == "first":
                    expect(
                        page.get_by_text("P–Ag 组内验收", exact=True).first
                    ).to_be_visible()
                context.close()
                print(name, count, "verified")
        browser.close()
    print("Release smoke checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("python", type=Path)
    args = parser.parse_args()
    verify(args.release.resolve(), args.python.absolute())
