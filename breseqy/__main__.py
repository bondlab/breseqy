"""breseqy entry point.

    breseqy                       open the app
    breseqy --selftest [OUTDIR]   check the installation end to end (no window)
    breseqy --report RUN_DIR ...  build a report (same options as python -m breseqy.report)
    breseqy --compare OUT RUN1 RUN2 ... [-r ref.gbk] [--names a,b]   compare samples
    breseqy --setup-engine        unpack the bundled breseq engine now
    breseqy --troubleshoot NAME   one troubleshooting test (used by the Troubleshooting tab)
"""
import sys


def _engine_cli():
    from breseqy.engine.locate import EngineNeedsSetup, find_engine, install_engine

    try:
        return find_engine()
    except EngineNeedsSetup as need:
        print(f"Setting up breseq (one time) in {need.target} …", flush=True)

        def prog(msg, i, n):
            if n and i == n:
                print(f"  {msg}: done", flush=True)
        return install_engine(need.archive, need.target, prog)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    argv = [a for a in argv if not a.startswith("-psn_")]  # old Finder launch argument
    if argv[:1] == ["--report"]:
        from breseqy.report.report import main as report_main
        return report_main(argv[1:])
    if argv[:1] == ["--compare"]:
        from breseqy.report.export import ensure_gui
        _engine_cli()
        ensure_gui()
        from breseqy.report.compare import main as compare_main
        return compare_main(argv[1:])
    if argv[:1] in (["--selftest"], ["--setup-engine"]):
        from breseqy.report.export import ensure_gui
        eng = _engine_cli()
        print("engine:", eng.root, eng.probe_versions(), flush=True)
        if argv[0] == "--setup-engine":
            return 0
        ensure_gui()
        from breseqy.selftest import run_selftest
        res = run_selftest(eng, argv[1] if len(argv) > 1 else None, progress=lambda m: print("…", m, flush=True))
        for m in res.messages:
            print("  ", m)
        print(f"SELFTEST {'PASSED' if res.ok else 'FAILED'} in {res.seconds:.0f}s -> {res.out_dir}")
        return 0 if res.ok else 1
    if argv[:1] == ["--troubleshoot"] and len(argv) > 1:
        from breseqy.troubleshoot import child_main
        return child_main(argv[1])
    if argv[:1] in (["-h"], ["--help"]):
        print(__doc__)
        return 0
    from breseqy.troubleshoot import enable_crash_traceback
    enable_crash_traceback()          # native crashes leave a Python traceback in ~/Library/Logs/breseqy
    from breseqy.app.main_window import run_app
    return run_app([sys.argv[0], *argv])


if __name__ == "__main__":
    sys.exit(main())
