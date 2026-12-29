"""Write the job lists jobs1.tsv ... jobs4.tsv of the L112.15 replay. Run from rank112-finish/extremality-audit (run.sh does)."""
import csv, shlex, subprocess, sys
from pathlib import Path
F = '../../../classification'
PY = 'python3'
def tsv(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
out = {1: [], 2: [], 3: [], 4: []}
def add(ph, name, cmd): out[ph].append((name, cmd))
# phase 1: independent of the regenerated shells
add(1, 'c3-projection', f'{PY} check_c3_projection.py')
add(1, 'zero-four', f'{PY} order3_zero_four.py tetrahedral-split80-rot.sobj')
add(1, 'pure-0', f'{PY} involutive_pure.py 0 4')
add(1, 'pure-2', f'{PY} involutive_pure.py 2 4')
add(1, 'fibers-0-8-0', f'{PY} involutive_order3_fibers.py 0 8 0 --zero-band unbalanced --fast')
add(1, 'positive-five', f'{PY} verify_positive_five_matches.py')
for r in tsv('../final-audit/U15-RESUME.tsv'):
    if r['status'] == 'verified':
        add(1, 'Q6-' + r['log'][:-4], f"{PY} involutive_order3_fibers.py 0 6 4 --side {r['side']} --start {r['start']} --stop {r['stop_exclusive']} --fast --package {F}")
add(1, 'pplus-0', f'{PY} involutive_order3_fibers.py 0 6 4 --fixed-pplus 0 --fast')
add(1, 'pplus-8', f'{PY} involutive_order3_fibers.py 0 6 4 --fixed-pplus 8 --fast')
add(1, 'six-equal-plan', f'{PY} involutive_six_equal.py 7056 18416 --plan')
for r in tsv('../final-audit/U15-Q6-EQUAL-RESUME.tsv'):
    if r['status'] == 'verified':
        par = ' --cyclic-parity' if 'PARITY' in r['log'] else ''
        add(1, 'EQ-' + r['log'][:-4], f"{PY} involutive_six_equal.py 7056 18416 --category {r['category']} --start {r['start']} --stop {r['stop_exclusive']} --proof-confirmed{par}")
for s in (0, 1):
    add(1, f'shells-{s}', f'{PY} verify_signed_shadow_inventory.py {s} && {PY} merge_signed_six_supplements.py {s} && {PY} verify_signed_six_inventory.py {s}')
add(1, 'triangles', 'mkdir -p build-orbit && cc -O3 -std=c11 order29_parity_triangles.c -o build-orbit/triangle-cover && '
    'build-orbit/triangle-cover involutive-neighbors/order29-triangle-edges-1.bin involutive-neighbors/order29-triangle-edges-2.bin && '
    'build-orbit/triangle-cover --verify involutive-neighbors/order29-triangle-edges-1.bin involutive-neighbors/order29-triangle-edges-2.bin && '
    'sha256sum involutive-neighbors/order29-triangle-edges-1.bin involutive-neighbors/order29-triangle-edges-2.bin')
# phase 2: needs the shells
add(2, 'shell-manifest-small', f'{PY} check_shell_manifest.py involutive-neighbors/shell-0-5.sobj involutive-neighbors/shell-1-5.sobj involutive-neighbors/signed-six-verified-union-0.npz involutive-neighbors/signed-six-verified-union-1.npz')
add(2, 'parity-inventory', f'{PY} verify_order29_parity_inventory.py --side0 involutive-neighbors/order29-parity-eight-sums-0-c63b277a4a70d8d5.npz '
    '--side1 involutive-neighbors/order29-parity-eight-side1-fixed-snapshot.npz --six0 involutive-neighbors/signed-six-verified-union-0.npz --six1 involutive-neighbors/signed-six-verified-union-1.npz')
for s in (0, 1):
    add(2, f'reflection-{s}', f'{PY} order29_reflection_parity.py {F} {s}')
    for d in (1, 2):
        add(2, f'same-sign-5-5-S{s}-D{d}', f'{PY} order29_same_sign_join.py {F} {s} {d}')
add(2, 'fixed-torus', f'{PY} signed_seven_fixed_torus.py')
stages = {0: 3, 1: 4}
for s, top in stages.items():
    listing = subprocess.run([sys.executable, 'rebuild_seven.py', str(s), '--through-stage', str(top), '--list'],
                             capture_output=True, text=True, check=True).stdout.splitlines()
    for line in listing:
        if line.startswith('Packaged seed') or line.startswith('export_signed_seven.py'):
            continue
        a = shlex.split(line)
        add(2, f'seven-src-{s}-' + '-'.join(a[1:6]).replace('--', ''), f'{PY} {line}')
    # phase 3: the exports, in order of stage (checked against the recorded hashes afterwards)
    ex = [l for l in listing if l.startswith('export_signed_seven.py')]
    add(3, f'export-{s}', ' && '.join(f'{PY} export_nohash.py {shlex.join(shlex.split(l)[1:])}' for l in ex))
# phase 4: the 56 intervals
for r in tsv('q8-interval-commands.tsv'):
    add(4, 'Q8-' + r['archived_log'][:-4], f"{PY} {r['sage_python_arguments']}")
for ph, jobs in out.items():
    with open(f'jobs{ph}.tsv', 'w') as f:
        for n, c in jobs: f.write(f'{n}\t{c}\n')
    print(ph, len(jobs))
