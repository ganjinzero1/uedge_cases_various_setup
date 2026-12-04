"""Compare a finished run of an example case with its stored reference.

    python tools/check_reference.py <case_dir>

- 1_uedge_novacuum, 2_uedge_vacuum, 5a_uedge_novacuum_wallrecyc, 5b_uedge_vacuum_wallrecyc:
  DEGAS2 is deterministic (fixed seed), so with the same inputs every file in tallies/
  must be identical to reference/tallies/.
- 3_vnm, 4_vnm_pfr: builds output/transport_matrix.h5 (scripts/exit_matrix.py)
  and compares it with reference/transport_matrix.h5 (500000 flights/group) with
  a z-test, so runs with fewer flights can be checked too (4_vnm_pfr: outer-wall
  and PFR blocks).
"""
import sys, filecmp, subprocess
from pathlib import Path
import numpy as np

case = Path(sys.argv[1]).resolve()
ref = case / 'reference'
if (ref / 'transport_matrix.h5').exists():
    import h5py
    subprocess.run([sys.executable, str(case / 'scripts/exit_matrix.py')], check=True)
    new = h5py.File(case / 'output/transport_matrix.h5')
    old = h5py.File(ref / 'transport_matrix.h5')
    blocks = [k for k in ('Mat', 'Mat_pf_D0') if k in old]   # outer wall (+ PFR)
    dbin = case / 'output/inputs_used/db.in'
    dbin = dbin if dbin.exists() else case / 'input/db.in'
    nfl = [int(l.split()[1]) for l in dbin.read_text().splitlines()
           if 'source_nflights' in l][0]
    ok = True
    for k in blocks:
        N, O = new[k][:], old[k][:]
        if nfl == 500000 and np.array_equal(N, O):
            print(f'{k}: identical to reference')
            continue
        sig = np.sqrt(O * (1 - O) / nfl + O * (1 - O) / 5e5)
        m = O > 0.005
        z = (N - O)[m] / sig[m]
        rms = np.sqrt((z ** 2).mean())
        print(f'{k}: {nfl} flights/group: rms z = {rms:.2f} (pure MC noise: 1), '
              f'|z|>3 for {100 * (abs(z) > 3).mean():.1f}% of {m.sum()} elements')
        ok &= rms < 1.3
else:
    names = sorted(p.name for p in (ref / 'tallies').iterdir())
    bad = [n for n in names if not filecmp.cmp(case / 'tallies' / n, ref / 'tallies' / n, shallow=False)]
    print(f'{len(names) - len(bad)}/{len(names)} tally files identical to reference')
    for n in bad:
        print('  differs:', n)
    ok = not bad
print('PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
