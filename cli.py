"""
uranodyne CLI entry point.

Usage:
    uranodyne info <field.fita>       -- show cube structure
    uranodyne pipeline run <config>   -- run IrenBLink pipeline from config
"""
import sys


def main():
    args = sys.argv[1:]
    if not args or args[0] in ("-h", "--help"):
        print(__doc__)
        return

    if args[0] == "info" and len(args) > 1:
        _cmd_info(args[1])
    else:
        print(f"Unknown command: {' '.join(args)}")
        print("Try: uranodyne --help")
        sys.exit(1)


def _cmd_info(path: str) -> None:
    from fita.io import read
    layers = read(path)
    print(f"FITA file: {path}")
    print(f"  {len(layers)} layer(s)")
    for l in layers:
        w = l.wave_cval
        ws = (f"{w*1e9:.0f} nm" if w and w < 1e-6 else
              f"{w*1e6:.2f} um" if w else "  ?  ")
        print(f"  [{l.layer_id:>2}] {l.name:<24}  {ws}  "
              f"blend={l.blend_mode}  {l.shape[1]}x{l.shape[0]} px")


if __name__ == "__main__":
    main()
