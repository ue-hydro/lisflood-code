#!/usr/bin/env python3
"""Run LISFLOOD on a basin with the coupling recorder AND the water-balance probe.

Copies the basin's LISFLOOD settings (the XML the coupling recording was made with)
and changes only PathOut, OpenWQRecordDir and StepEnd, so the run reproduces the
recording's first steps exactly and adds the D_* water-balance terms (probe.py).

usage: python run_probe.py BASIN_SETTINGS.xml OUT_DIR --end DD/MM/YYYY [--no-probe]
       (--no-probe: the coupling recording alone, as a production recording)
"""
import argparse
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[3]            # .../src (holds the lisflood package)


def setvar(txt, name, value):
    pat = re.compile(r'(<textvar\s+name="%s"\s+value=\s*")([^"]*)(")' % name)
    txt, n = pat.subn(lambda m: m.group(1) + value + m.group(3), txt, count=1)
    if n != 1:
        raise SystemExit(f"textvar {name} not found")
    return txt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("settings")
    ap.add_argument("out_dir")
    ap.add_argument("--end", required=True)
    ap.add_argument("--no-probe", action="store_true", help="record the coupling fields only")
    a = ap.parse_args()
    out = Path(a.out_dir).resolve()
    (out / "out").mkdir(parents=True, exist_ok=True)
    txt = Path(a.settings).read_text()
    txt = setvar(txt, "PathOut", str(out / "out") + "/")
    txt = setvar(txt, "OpenWQRecordDir", str(out / "openwq_record"))
    txt = setvar(txt, "StepEnd", f"{a.end} 00:00")
    xml = out / "probe_settings.xml"
    xml.write_text(txt)
    sys.path.insert(0, str(SRC))
    sys.path.insert(0, str(HERE))
    if not a.no_probe:
        import probe
        probe.install()
    from lisflood.main import main as lisflood_main
    return lisflood_main(str(xml))


if __name__ == "__main__":
    sys.exit(main())
