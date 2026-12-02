"""Troubleshooting: small tests of each part breseqy depends on, and the log they write.

Risky tests (Qt drawing, PDF writing, the report, the self-test) run in a separate process
(`breseqy --troubleshoot NAME`), so a crash there is recorded as a result instead of closing the app.
Each child prints lines, then a last line `RESULT PASS|FAIL message`.

The log (one file on the Desktop) is written and flushed before and after every step, so if
breseqy itself crashes the last line shows what it was doing.
"""
from __future__ import annotations

import os
import platform
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from breseqy import __version__

LOG_NAME = "breseqy-troubleshooting.log"
CRASH_LOG = Path.home() / "Library" / "Logs" / "breseqy" / "crash-traceback.log"


@dataclass
class Result:
    ok: bool
    summary: str
    details: str = ""


# ----------------------------------------------------------------------------- the log
class TroubleLog:
    def __init__(self, path: Path | None = None):
        desktop = Path.home() / "Desktop"
        self.path = path or (desktop if desktop.is_dir() else Path.home()) / LOG_NAME

    def write(self, text: str) -> None:
        stamp = time.strftime("%Y-%m-%d %H:%M:%S")
        with open(self.path, "a", encoding="utf-8") as fh:
            for line in text.rstrip("\n").splitlines() or [""]:
                fh.write(f"[{stamp}] {line}\n")
            fh.flush()
            os.fsync(fh.fileno())        # on disk now, in case the next step crashes breseqy

    def section(self, title: str) -> None:
        self.write(f"\n===== {title} =====")


# ------------------------------------------------------------------- in-process tests
def _run(cmd: list[str], timeout: float = 60, env: dict | None = None) -> tuple[int, str]:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
        return p.returncode, (p.stdout + p.stderr).strip()
    except FileNotFoundError as exc:
        return 127, str(exc)
    except subprocess.TimeoutExpired:
        return 124, f"timed out after {timeout:.0f} s"


def system_info() -> Result:
    lines = [f"breseqy {__version__}",
             f"macOS {platform.mac_ver()[0] or '?'} / {platform.platform()}",
             f"machine: {platform.machine()}"]
    code, out = _run(["/usr/sbin/sysctl", "-n", "sysctl.proc_translated"], 5)
    if code == 0 and out.strip() == "1":
        lines.append("RUNNING UNDER ROSETTA (Intel translation) — breseqy is built for Apple Silicon")
    code, out = _run(["/usr/sbin/sysctl", "-n", "machdep.cpu.brand_string"], 5)
    lines.append(f"CPU: {out.strip() if code == 0 else '?'}; processors: {os.cpu_count()}")
    code, out = _run(["/usr/sbin/sysctl", "-n", "hw.memsize"], 5)
    if code == 0 and out.strip().isdigit():
        lines.append(f"memory: {int(out) / 2**30:.0f} GB")
    exe = Path(sys.executable)
    frozen = getattr(sys, "frozen", False)
    lines.append(f"running from: {exe}" + (" (installed app)" if frozen else " (Python source)"))
    if "AppTranslocation" in str(exe):
        lines.append("APP IS TRANSLOCATED: macOS is running it from a hidden read-only copy. Drag breseqy to "
                     "Applications and open it from there.")
    if str(exe).startswith("/Volumes/"):
        lines.append("APP IS RUNNING FROM THE DISK IMAGE: copy it to Applications first.")
    for p in (Path.home(), Path(tempfile.gettempdir())):
        try:
            lines.append(f"free space at {p}: {shutil.disk_usage(p).free / 2**30:.1f} GB")
        except OSError:
            pass
    lines.append("language settings: " + ", ".join(f"{k}={os.environ.get(k, '(unset)')}" for k in ("LANG", "LC_ALL")))
    try:
        import PySide6
        from PySide6.QtCore import qVersion
        lines.append(f"Python {sys.version.split()[0]}, PySide6 {PySide6.__version__}, Qt {qVersion()}")
    except Exception as exc:
        lines.append(f"Qt not importable: {exc}")
    warn = [l for l in lines if l.isupper() or l.startswith(("RUNNING", "APP IS"))]
    return Result(not warn, "system details recorded" + (" — see warnings" if warn else ""), "\n".join(lines))


def engine_check() -> Result:
    from breseqy.engine.locate import EngineNeedsSetup, find_engine
    try:
        eng = find_engine()
    except EngineNeedsSetup as need:
        return Result(False, f"breseq isn't unpacked yet (would go to {need.target})")
    except Exception as exc:
        return Result(False, f"breseq engine not found: {exc}")
    missing = eng.missing_tools()
    versions = eng.probe_versions()
    det = f"engine folder: {eng.root}\nversions: {versions}\nmissing tools: {missing or 'none'}"
    if " " in str(eng.root):
        det += "\nWARNING: the engine path contains a space; R cannot start from such a path."
    return Result(not missing and all(versions.values()), "engine found" if not missing else "tools missing", det)


def _engine_tool_test(args_fn, ok_fn, what: str, timeout: float = 120) -> Result:
    from breseqy.engine.locate import find_engine
    try:
        eng = find_engine()
    except Exception as exc:
        return Result(False, f"no engine: {exc}")
    tmp = Path(tempfile.mkdtemp(prefix="breseqy_trouble_"))
    cmd = args_fn(eng, tmp)
    code, out = _run(cmd, timeout, eng.environment())
    ok = code == 0 and ok_fn(out, tmp)
    sig = f" (killed by signal {-code})" if code < 0 else ""
    return Result(ok, f"{what} {'works' if ok else 'FAILED'} (exit code {code}{sig})",
                  "$ " + " ".join(str(c) for c in cmd) + "\n" + out[-3000:])


def r_basic() -> Result:
    return _engine_tool_test(lambda e, t: [str(e.tool("Rscript")), "-e", "cat(R.version.string, 2 + 2, '\\n')"],
                             lambda out, t: "4" in out, "R")


def r_plot() -> Result:
    """breseq draws coverage plots with R; this checks R's PNG and PDF devices."""
    def args(e, t):
        script = t / "plot.R"
        script.write_text(f'png("{t}/a.png", 400, 300); plot(1:10); dev.off()\n'
                          f'pdf("{t}/a.pdf"); plot(1:10); dev.off()\ncat("plots written\\n")\n')
        return [str(e.tool("Rscript")), str(script)]
    return _engine_tool_test(args, lambda out, t: (t / "a.png").exists() and (t / "a.pdf").exists(),
                             "R plotting (PNG and PDF)")


def breseq_version() -> Result:
    return _engine_tool_test(lambda e, t: [str(e.tool("breseq")), "--version"],
                             lambda out, t: "breseq" in out, "breseq")


def bowtie2_index() -> Result:
    def args(e, t):
        import random
        rng = random.Random(1)
        (t / "ref.fa").write_text(">x\n" + "".join(rng.choice("ACGT") for _ in range(5000)) + "\n")
        return [str(e.tool("bowtie2-build")), "-q", str(t / "ref.fa"), str(t / "ref")]
    return _engine_tool_test(args, lambda out, t: any(t.glob("ref*.bt2")), "bowtie2 index building")


def write_access(extra: list[str] | None = None) -> Result:
    places = [Path.home(), Path.home() / "Desktop", Path.home() / "Documents", Path(tempfile.gettempdir()),
              Path.home() / "Library" / "breseqy"] + [Path(p) for p in (extra or []) if p]
    lines, bad = [], []
    for p in places:
        try:
            p.mkdir(parents=True, exist_ok=True)
            f = p / ".breseqy_write_test"
            f.write_text("ok")
            f.unlink()
            lines.append(f"can write: {p}")
        except OSError as exc:
            lines.append(f"CANNOT WRITE: {p} ({exc})")
            bad.append(str(p))
    return Result(not bad, "all folders writable" if not bad else f"can't write {len(bad)} folder(s)", "\n".join(lines))


def interpro_check() -> Result:
    from breseqy.report.interpro import check_connection
    ok, msg = check_connection()
    return Result(ok, msg)


def crash_reports() -> Result:
    """macOS crash reports for breseqy, and the traceback file this version writes when it crashes."""
    lines = []
    folders = [Path.home() / "Library" / "Logs" / "DiagnosticReports",
               Path.home() / "Library" / "Logs" / "DiagnosticReports" / "Retired"]
    reports = sorted((p for d in folders if d.is_dir() for p in d.iterdir()
                      if "breseqy" in p.name.lower() or "python" in p.name.lower()),
                     key=lambda p: p.stat().st_mtime, reverse=True)
    lines.append(f"{len(reports)} macOS crash report(s) for breseqy or Python")
    for p in reports[:3]:
        lines.append(f"--- {p.name} ({time.strftime('%Y-%m-%d %H:%M', time.localtime(p.stat().st_mtime))})")
        try:
            text = p.read_text(errors="replace")
            keep = [l for l in text.splitlines()
                    if any(k in l for k in ('"exception"', "Exception Type", "Exception Codes", "Termination",
                                            "Crashed Thread", '"crashed"', "Thread 0 Crashed", "QtGui",
                                            "QtCore", "QPainter", "QFont", "libqcocoa", "faulted"))]
            lines += keep[:40] or text.splitlines()[:40]
        except OSError as exc:
            lines.append(f"(couldn't read: {exc})")
    if CRASH_LOG.exists():
        lines.append(f"--- Python traceback file {CRASH_LOG} (last 60 lines)")
        lines += CRASH_LOG.read_text(errors="replace").splitlines()[-60:]
    found = bool(reports) or (CRASH_LOG.exists() and CRASH_LOG.stat().st_size > 0)
    return Result(True, "crash reports collected" if found else "no crash reports found", "\n".join(lines))


# ------------------------------------------------------------- tests in a child process
def child_command(name: str) -> list[str]:
    if getattr(sys, "frozen", False):
        return [sys.executable, "--troubleshoot", name]
    return [sys.executable, "-m", "breseqy", "--troubleshoot", name]


def run_child(name: str, timeout: float = 300) -> Result:
    env = dict(os.environ)
    env.pop("QT_QPA_PLATFORM", None)          # draw the way the app does, not offscreen
    code, out = _run(child_command(name), timeout, env)
    last = next((l for l in reversed(out.splitlines()) if l.startswith("RESULT ")), "")
    if code < 0:
        try:
            sig = signal.Signals(-code).name
        except ValueError:
            sig = str(-code)
        return Result(False, f"CRASHED with signal {-code} ({sig}) — this is the kind of crash the user sees", out[-4000:])
    if last:
        return Result(last.startswith("RESULT PASS"), last.split(" ", 2)[2] if last.count(" ") >= 2 else last, out[-4000:])
    return Result(False, f"stopped without a result (exit code {code})", out[-4000:])


_SVG = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 400 200" width="400" height="200">'
        '<rect x="10" y="10" width="380" height="180" fill="#dde"/><text x="30" y="100" font-size="24" '
        'font-family="Helvetica">breseqy test ÅΔ→</text><path d="M30 150 L370 150" stroke="red"/></svg>')


def _child(name: str) -> tuple[bool, str]:
    """Runs inside `breseqy --troubleshoot NAME`."""
    import threading
    if name == "imports":
        mods = ["Bio", "Bio.SeqIO", "numpy", "jinja2", "yaml", "PySide6.QtCore", "PySide6.QtGui", "PySide6.QtWidgets",
                "PySide6.QtSvg", "certifi"]
        bad = []
        for m in mods:
            try:
                __import__(m)
                print("imported", m)
            except Exception as exc:
                bad.append(f"{m}: {exc}")
        return not bad, "all Python parts load" if not bad else "missing: " + "; ".join(bad)
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])       # the real window system, like the app
    print("Qt platform:", app.platformName())
    from breseqy.report.export import svg_to_png, svgs_to_pdf
    tmp = Path(tempfile.mkdtemp(prefix="breseqy_trouble_"))

    def in_thread(fn):
        err = []
        t = threading.Thread(target=lambda: _catch(fn, err))
        t.start()
        t.join(120)
        if err:
            raise err[0]

    if name == "draw_main":
        svg_to_png(_SVG, str(tmp / "a.png"))
        return (tmp / "a.png").stat().st_size > 1000, f"picture drawn on the main thread ({tmp / 'a.png'})"
    if name == "draw_thread":
        print("drawing a picture on a background thread (as the report does)…", flush=True)
        in_thread(lambda: svg_to_png(_SVG, str(tmp / "b.png")))
        return (tmp / "b.png").exists(), "picture drawn on a background thread"
    if name == "pdf_main":
        svgs_to_pdf([_SVG, _SVG], str(tmp / "a.pdf"), title="test")
        return (tmp / "a.pdf").stat().st_size > 500, "PDF written on the main thread"
    if name == "pdf_thread":
        print("writing a PDF on a background thread (as the report does)…", flush=True)
        in_thread(lambda: svgs_to_pdf([_SVG, _SVG], str(tmp / "b.pdf"), title="test"))
        return (tmp / "b.pdf").exists(), "PDF written on a background thread"
    if name == "report":
        run = _tiny_run(tmp)
        from breseqy.report.report import build_report
        print("building a report on a background thread (as the app does)…", flush=True)
        out = []
        in_thread(lambda: out.append(build_report(run, link_breseq_index=False, save_unmapped=False)))
        r = out[0]
        return r.html.exists(), f"report built: {r.html}"
    if name == "browser_qt":
        from PySide6.QtCore import QTimer, QUrl
        from PySide6.QtGui import QDesktopServices
        page = _test_page(tmp)
        print("asking Qt to open", page, "in the web browser (the call breseqy makes)…", flush=True)
        ok = QDesktopServices.openUrl(QUrl.fromLocalFile(str(page)))
        QTimer.singleShot(3000, app.quit)        # stay alive a moment, as the app would
        app.exec()
        return bool(ok), "Qt opened the test page in the browser" if ok else "Qt reported it couldn't open the browser"
    if name == "selftest":
        from breseqy.engine.locate import find_engine
        from breseqy.selftest import run_selftest
        res = run_selftest(find_engine(), tmp / "selftest", progress=lambda m: print("…", m, flush=True))
        for m in res.messages:
            print(m)
        return res.ok, f"self-test {'passed' if res.ok else 'failed'} in {res.seconds:.0f} s"
    return False, f"unknown test {name}"


def _test_page(folder: Path) -> Path:
    page = folder / "breseqy_browser_test.html"
    page.write_text("<!doctype html><meta charset=utf-8><title>breseqy test</title>"
                    "<h1>breseqy can open your web browser.</h1><p>You can close this page.</p>")
    return page


def browser_open_command() -> Result:
    """Open a test page with macOS's own `open` command (not Qt), for comparison."""
    page = _test_page(Path(tempfile.mkdtemp(prefix="breseqy_trouble_")))
    code, out = _run(["/usr/bin/open", str(page)], 20)
    code2, handler = _run(["/usr/bin/defaults", "read",
                           "com.apple.LaunchServices/com.apple.launchservices.secure", "LSHandlers"], 10)
    default = ""
    if code2 == 0:
        import re
        m = re.search(r'LSHandlerRoleAll = "([^"]+)";\s*LSHandlerURLScheme = https', handler)
        default = m.group(1) if m else ""
    return Result(code == 0, "the browser opened with macOS's open command" if code == 0 else
                  f"macOS couldn't open the page (exit code {code})",
                  f"page: {page}\n{out}\ndefault browser: {default or 'not recorded (Safari)'}")


def _catch(fn, err):
    try:
        fn()
    except Exception as exc:
        err.append(exc)


def _tiny_run(tmp: Path) -> Path:
    """A minimal breseq-style results folder (one gene, three mutations), no breseq needed."""
    cds = "ATG" + "AAA" * 10 + "GGC" * 10 + "CTG" * 8 + "TAA"
    seq = "C" * 100 + cds + "T" * 110
    run = tmp / "run"
    (run / "data").mkdir(parents=True)
    (run / "output").mkdir()
    (run / "data" / "reference.gff3").write_text(
        "##gff-version 3\n##sequence-region\tchr\t1\t300\n"
        "chr\t.\tCDS\t101\t190\t.\t+\t0\tAlias=A_1;ID=A_1;Name=geneA;Note=test protein\n"
        f"##FASTA\n>chr\n{seq}\n")
    (run / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\nSNP\t1\t.\tchr\t104\tT\n"
                                              "SNP\t2\t.\tchr\t134\tC\nDEL\t3\t.\tchr\t107\t1\n")
    return run


def child_main(name: str) -> int:
    print(f"breseqy {__version__} troubleshooting test: {name}", flush=True)
    try:
        ok, msg = _child(name)
    except Exception as exc:
        import traceback
        traceback.print_exc()
        ok, msg = False, f"error: {exc}"
    print(f"RESULT {'PASS' if ok else 'FAIL'} {msg}", flush=True)
    return 0 if ok else 1


def enable_crash_traceback() -> None:
    """Write a Python traceback of every thread to CRASH_LOG if breseqy crashes natively."""
    import faulthandler
    try:
        CRASH_LOG.parent.mkdir(parents=True, exist_ok=True)
        fh = open(CRASH_LOG, "a", encoding="utf-8")
        fh.write(f"\n--- breseqy {__version__} started {time.strftime('%Y-%m-%d %H:%M:%S')} ---\n")
        fh.flush()
        faulthandler.enable(file=fh, all_threads=True)
        enable_crash_traceback._fh = fh     # keep it open for the life of the app
    except OSError:
        pass
