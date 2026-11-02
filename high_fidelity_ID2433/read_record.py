# -*- coding: utf-8 -*-
"""
read_record.py — ground-motion record reader.

Replacement for the OpenSees ``ReadRecord.py`` helper (which is not present
in this folder). Converts a PEER ``.at2`` file into a bare one-value-per-line
``.dat`` file that ``timeSeries('Path', ..., '-filePath', ...)`` can read, and
returns ``(dt, nPts)``.

Handles both header styles:
  * PEER  : ``NPTS=  1559, DT= .0200 SEC``
  * legacy: ``1559 points at equal spacing of 0.02 sec``
"""

import re

_PEER = re.compile(r'NPTS\s*=\s*([0-9]+)\s*,?\s*DT\s*=\s*([0-9.eE+-]+)', re.I)
_LEGACY = re.compile(r'([0-9]+)\s+points\s+at\s+equal\s+spacing\s+of\s+'
                     r'([0-9.eE+-]+)\s*sec', re.I)
_NUM = re.compile(r'[-+]?[0-9]*\.?[0-9]+(?:[eEdD][-+]?[0-9]+)?')


def read_record(in_filename, out_filename=None):
    """Parse ``in_filename`` (.at2); optionally write ``out_filename`` (.dat).

    Returns ``(dt, nPts)``.
    """
    with open(in_filename, 'r') as fh:
        lines = fh.readlines()

    dt = None
    n_pts = None
    data_start = 0
    for i, line in enumerate(lines):
        m = _PEER.search(line) or _LEGACY.search(line)
        if m:
            n_pts = int(m.group(1))
            dt = float(m.group(2))
            data_start = i + 1
            # skip any remaining descriptive header lines
            while data_start < len(lines) and not _is_data(lines[data_start]):
                data_start += 1
            break

    if dt is None:
        raise ValueError(f"could not find NPTS/DT in the header of {in_filename}")

    values = []
    for line in lines[data_start:]:
        values.extend(float(v.replace('D', 'E').replace('d', 'E'))
                      for v in _NUM.findall(line))

    if n_pts and len(values) != n_pts:
        print(f"read_record: warning - header says {n_pts} points, "
              f"read {len(values)}")
        n_pts = len(values)

    if out_filename:
        with open(out_filename, 'w') as fh:
            fh.write('\n'.join(f"{v:.6f}" for v in values))
            fh.write('\n')

    return dt, n_pts


def _is_data(line):
    """True if the line looks like pure numeric data."""
    stripped = line.strip()
    if not stripped:
        return False
    return all(_NUM.fullmatch(tok.replace('D', 'E').replace('d', 'E'))
               for tok in stripped.split())


# keep the OpenSees spelling working too
ReadRecord = read_record


if __name__ == "__main__":
    print(read_record('elCentro.at2', 'elCentro.dat'))
