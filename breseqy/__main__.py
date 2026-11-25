import sys


def main() -> int:
    from breseqy.app.main_window import run_app

    return run_app(sys.argv)


if __name__ == "__main__":
    sys.exit(main())
