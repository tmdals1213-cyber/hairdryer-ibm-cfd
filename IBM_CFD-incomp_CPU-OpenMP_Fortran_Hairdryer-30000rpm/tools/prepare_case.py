"""Validate separately supplied private assets and prepare a NEW run; never solve."""
from pathlib import Path
import argparse
import hashlib
import json
import math
import shutil
import struct

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''): h.update(block)
    return h.hexdigest()


def check_function(path, expected):
    with path.open('rb') as f:
        raw = f.read(68)
    if len(raw) != 68: raise ValueError('Truncated geometry header')
    magic, nx, ny, nz, *metrics = struct.unpack('<8s3i6d', raw)
    if magic != b'LICAFN02' or min(nx, ny, nz) < 2:
        raise ValueError('Invalid LICAFN02 geometry')
    if not all(math.isfinite(v) for v in metrics) or min(metrics[3:]) <= 0:
        raise ValueError('Invalid geometry coordinates/spacing')
    if path.stat().st_size != 68 + 4 * nx * ny * nz:
        raise ValueError('Geometry size mismatch')
    digest = sha(path)
    if digest != expected:
        raise ValueError('Geometry hash mismatch: this is a case-specific solver, not an arbitrary STL runner')
    return {'sha256': digest, 'shape': [nx, ny, nz]}


def restart_header(path):
    records = []
    with path.open('rb') as f:
        for _ in range(2):
            marker = f.read(4)
            if len(marker) != 4: raise ValueError('Missing restart record')
            length, = struct.unpack('<i', marker)
            if length != 32: raise ValueError('Unexpected restart precision/record format')
            data = f.read(length)
            if len(data) != length or f.read(4) != marker:
                raise ValueError('Corrupt restart header')
            records.append(data)
    nx, ny, nz, re = struct.unpack('<qqqd', records[0])
    step, segment_step, time, dt = struct.unpack('<qqdd', records[1])
    grid_dims = tuple(map(int, (ROOT / 'setup/grid.dat').read_text().split()[:3]))
    if (nx, ny, nz) != grid_dims: raise ValueError('Restart grid mismatch')
    if not all(math.isfinite(v) for v in (re, time, dt)) or time < 0 or dt <= 0:
        raise ValueError('Invalid restart time/scales')
    expected_re = (.02149 * 5000 * math.pi / 60) * .02149 / 1.5e-5
    if abs(re - expected_re) > 1e-6 * expected_re: raise ValueError('Restart Reynolds scale mismatch')
    return {'step': step, 'segment_step': segment_step, 'time_s': time * 60 / (5000 * math.pi),
            'dt_s': dt * 60 / (5000 * math.pi), 'sha256': sha(path)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fixed',type=Path,required=True);p.add_argument('--rotor',type=Path,required=True)
    p.add_argument('--restart',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--steps',type=int,default=30);a=p.parse_args()
    if not 1<=a.steps<=20000:p.error('Use1..20000 steps; default30 is commissioning only')
    case=json.loads((ROOT/'setup/case.json').read_text())
    geometry={name:check_function(path,case['required_private_geometry_sha256'][name]) for name,path in [('fixed',a.fixed),('rotor',a.rotor)]}
    restart=restart_header(a.restart)
    if restart['sha256']!=case['restart_sha256'] or abs(restart['time_s']-case['restart_time_s'])>1e-10:
        p.error('Expected accepted10,000rpm checkpoint for exact historical replay. New geometry/initial conditions require a reviewed new case.')
    output=a.output.resolve();output.mkdir(parents=True,exist_ok=False)
    for path in (ROOT/'setup').iterdir():
        if path.suffix in ['.in','.dat']:shutil.copy2(path,output/path.name)
    lines=(output/'lica.in').read_text().splitlines();lines[3]=f'{a.steps} 20 100 1';lines[14]='initial.fld'
    (output/'lica.in').write_text('\n'.join(lines)+'\n')
    (output/'geometry.in').write_text(str(a.fixed.resolve())+'\n'+str(a.rotor.resolve())+'\n')
    shutil.copy2(a.restart,output/'initial.fld')
    (output/'setup_receipt.json').write_text(json.dumps({'status':'PREPARED_NOT_LAUNCHED','geometry':geometry,'restart':restart,'steps':a.steps},indent=2))
    print('PREPARED_NOT_LAUNCHED:',output)
if __name__=='__main__':main()
