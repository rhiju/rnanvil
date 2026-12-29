"""Run isolated reference and native searches on the same unsolved inputs."""
import concurrent.futures
import csv as csv_io
import json
import os
from pathlib import Path
import subprocess

names = 'ef_fast_polish ef_sa_bp1 p97_quota p100b_quota solver_f_quota switch_polish boltz_bpp_polish v2_boltz_repair'.split()
csv = 'work/sample.csv'
seconds, seed = '5', '17'
python = os.environ['INV_RNA_PY']


def run(args):
    proc = subprocess.run(args, text=True, capture_output=True, timeout=60)
    if proc.returncode and not (proc.stdout.strip().startswith('{') and json.loads(proc.stdout).get('solved') is False):
        raise RuntimeError(str(args[:4]) + proc.stderr[-500:] + proc.stdout[-300:])
    return proc.stdout.strip()


def verify(pid, seq):
    rec = json.loads(run(['./rnanvil', '--csv', csv, '--ids', pid, '--threads', '1',
                          '--eval-only', '--seq', seq]))
    return rec['solved'] and rec['bp'] == 0


def compare(job):
    m, pid = job
    s = seeds[pid]
    args = ['--csv', csv, '--seconds', seconds, '--seed', seed]
    script = Path('omni_plugins', names[m]+'.py')
    if m == 0:
        path = Path('work', pid+'.jsonl')
        run([python, script, *args, '--ids', pid, '--seeds-json', 'work/seeds.json', '--out', path])
        ref = json.loads(path.read_text())
    else:
        if m in (2, 3):
            args += ['--solver', str(script.resolve())]
            script = 'omni_plugins/run_repro_solver.py'
        cmd = [python, script]
        if m == 1:
            # This plugin expects (structure, score) but the staged backend
            # returns only the structure. The unused score is a placeholder.
            cmd = [python, '-c', """
import sys
sys.path.insert(0, 'omni_plugins')
import ef_sa_bp1, ef_backend
fold = ef_backend.EternaFoldLib.contrafold_viterbi
ef_backend.EternaFoldLib.contrafold_viterbi = lambda self, seq: (fold(self, seq), None)
ef_sa_bp1.main()
"""]
        raw = run([*cmd, *args, '--puzzle-id', pid, '--init-seq', s, '--json'])
        ref = json.loads(raw.splitlines()[-1])
    if ref.get('error'):
        raise RuntimeError(ref['error'])
    cpp = run(['work/driver', csv, pid, str(m), s, seconds, seed]).split()
    py_ok, cpp_ok = bool(ref['solved']), cpp[0] == '1'
    return [names[m], pid, py_ok, cpp_ok, not py_ok or verify(pid, ref['sequence']),
            not cpp_ok or verify(pid, cpp[3]), cpp[1:3], ref.get('bp')]


with concurrent.futures.ThreadPoolExecutor(28) as pool:
    rows, seeds = [], {}
    for line in Path('tests/rescue_seeds.tsv').read_text().splitlines():
        pid, folder, states, seq = line.split()
        rows.append(dict(puzzle_id=pid, folder=folder, states=int(states)))
        seeds[pid] = seq
    archive = os.getenv('RNANVIL_ARCHIVE', '../../rnanvil/work/eterna_all_supported_v2.csv')
    with open(csv, 'w', newline='') as output:
        writer = None
        pending = set(seeds)
        for src in ('examples/sample_puzzles.csv', archive):
            with open(src, newline='') as inp:
                for r in csv_io.DictReader(inp):
                    if r['puzzle_id'] in pending:
                        if not writer:
                            writer = csv_io.DictWriter(output, fieldnames=list(r), extrasaction='ignore')
                            writer.writeheader()
                        writer.writerow(r)
                        pending.remove(r['puzzle_id'])
        assert not pending, pending
    assert not any(pool.map(lambda pid: verify(pid, seeds[pid]), seeds))
    Path('work/seeds.json').write_text(json.dumps({k: {'best_feas_seq': s} for k, s in seeds.items()}))
    jobs = []
    for r in rows:
        methods = [5] if r['states'] > 1 else {
            'Vienna': [2, 3, 4, 6], 'Vienna2': [4, 7], 'EternaFold': [0, 1], 'LinearFoldE': [0]
        }[r['folder']]
        for m in methods:
            jobs.append((m, r['puzzle_id']))
    failures = 0
    futures = {pool.submit(compare, job): job for job in jobs}
    for future in concurrent.futures.as_completed(futures):
        try:
            result = future.result()
            failures += (result[2] and not result[3]) or not all(result[4:6])
            print(json.dumps(result), flush=True)
        except Exception as exc:
            failures += 1
            print('ERROR', futures[future], repr(exc), flush=True)

raise SystemExit(int(bool(failures)))
