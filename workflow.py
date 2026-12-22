"""One action per invocation. Project inputs are never overwritten."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import uuid

HERE = Path(__file__).resolve().parent
SKILL_ROOT = HERE
ROOT = HERE.parent if HERE.name == '00script' else HERE
SCRIPTS = SKILL_ROOT / 'scripts'
sys.path.insert(0, str(SCRIPTS))
from review_gate import ANN, COUNTS, MAP, PAIRS, STEPS, required

STATE = Path('human_review.yaml')  # JSON is a strict, unambiguous subset of YAML 1.2
WORK = Path('analysis-review')
DATA = WORK / 'results'
ORDER = list(STEPS)


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(folder):
    return {p.relative_to(folder).as_posix(): sha(p) for p in sorted(folder.rglob('*'))
            if p.is_file() and '__pycache__' not in p.parts}


def inputs():
    files = [COUNTS, MAP, PAIRS, ANN, 'annotation_source.txt']
    files.extend('legacy/' + f for f in inventory(Path('legacy')))
    return {name: sha(required(name)) for name in files}


def code_version():
    return hashlib.sha256(json.dumps([sha(Path(__file__)), inventory(SCRIPTS)], sort_keys=True).encode()).hexdigest()


def save(state):
    tmp = WORK / 'state.tmp'
    tmp.write_text(json.dumps(state, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    tmp.replace(STATE)


def initialize(bcv):
    if STATE.exists() or WORK.exists():
        raise SystemExit('Existing run; start a new project directory. No files replaced.')
    if not math.isfinite(bcv) or bcv <= 0:
        raise SystemExit('Supply a positive prior BCV.')
    state = dict(schema=2, project=str(Path.cwd().resolve()), bcv=bcv, inputs=inputs(),
                 code=code_version(), steps=ORDER, history=[], created=now())
    DATA.mkdir(parents=True)
    save(state)
    print('Initialized. Run 01 only after confirming the proposed inputs.')


def load():
    state = json.loads(required(STATE).read_text(encoding='utf8'))
    if (state['schema'] != 2 or state['steps'] != ORDER
            or state['inputs'] != inputs() or state['code'] != code_version()):
        raise SystemExit('Inputs, location or code changed. Start a fresh reviewed run.')
    events = state['history']
    if len(events) > len(ORDER):
        raise SystemExit('Unexpected review history')
    known = {}
    for i, event in enumerate(events):
        step = ORDER[i]
        if event['step'] != step or event['status'] not in ('pending','approved','rejected'):
            raise SystemExit('Invalid or out-of-order review record')
        if event['status'] != 'approved' and i != len(events)-1:
            raise SystemExit('A previous step is not approved')
        if event['status'] != 'pending' and not all(event.get(k, '').strip() for k in ('reviewer','comment','reviewed_at')):
            raise SystemExit('Incomplete human decision')
        if not event['files'] or set(known).intersection(event['files']):
            raise SystemExit('Missing or duplicate output record')
        known.update(event['files'])
        if event['digest'] != digest(state, i):
            raise SystemExit('Review record changed')
    if inventory(DATA) != known:
        raise SystemExit('Output added, removed or modified; review invalid. Start a fresh project.')
    return state


def digest(state, i):
    row = state['history'][i]
    content = [state['inputs'], state['bcv'], state['code'], state['history'][:i], row['step'], row['run'], row['files']]
    return hashlib.sha256(json.dumps(content, sort_keys=True).encode()).hexdigest()


def current(state):
    history = state['history']
    if history and history[-1]['status'] != 'approved':
        raise SystemExit(f"Step {history[-1]['step']} is {history[-1]['status']}. No further execution.")
    return ORDER[len(history)] if len(history) < len(ORDER) else None


def status(state):
    for step, event in zip(ORDER, state['history']):
        print(step, event['status'], event.get('reviewer',''), STEPS[step][2])
    if state['history'] and state['history'][-1]['status'] != 'approved':
        print('STOP. Inspect', DATA / 'review' / (state['history'][-1]['step'] + '.log'))
    else:
        print('Next:', current(state) or 'release')


def review(state, step, decision, reviewer, comment):
    if not sys.stdin.isatty() or os.getenv('CI'):
        raise SystemExit('A human must review interactively outside CI.')
    if not reviewer.strip() or not comment.strip():
        raise SystemExit('Reviewer and decision rationale are required.')
    if not state['history'] or state['history'][-1]['step'] != step or state['history'][-1]['status'] != 'pending':
        raise SystemExit('Only the current pending step can be reviewed.')
    event = state['history'][-1]
    print(STEPS[step][2], '—', len(event['files']), 'files under', DATA)
    print((DATA/'review'/f'{step}.log').read_text(encoding='utf8', errors='replace')[-2400:])
    challenge = f"{decision} {step} {event['digest'][:10]}"
    if input(f'After inspecting the files type {challenge} : ').strip() != challenge:
        raise SystemExit('No decision recorded.')
    if load() != state:
        raise SystemExit('State changed during review.')
    event.update(status={'approve':'approved','reject':'rejected'}[decision], reviewer=reviewer.strip(),
                 comment=comment.strip(), reviewed_at=now())
    save(state)
    status(state)


def worker(step, work, bcv, log):
    name, args, title = STEPS[step]
    run = uuid.uuid4().hex
    (work/'.review-run').write_text(run, encoding='ascii')
    env = dict(os.environ, RNA_REVIEW_RUN=run, RNA_REVIEW_STEP=step, RNA_BCV=str(bcv),
               PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1', MPLBACKEND='Agg')
    cmd = [sys.executable, '-B']
    if name.endswith('.R'):
        cmd = [os.getenv('RSCRIPT', 'Rscript'), '--vanilla']
    if step == '03':
        args = args + [str(bcv)]
    print(step, title, flush=True)
    with log.open('wb') as stream:
        stream.write(f'{step} {title}\n'.encode())
        stream.flush()
        rc = subprocess.run(cmd + [str(SCRIPTS/name)] + args, cwd=work, env=env,
                            stdout=stream, stderr=subprocess.STDOUT).returncode
    if rc:
        raise SystemExit(log.read_text(encoding='utf8', errors='replace')[-4000:])


def run(state, step):
    if current(state) != step:
        raise SystemExit('Out of order. Next step: ' + str(current(state)))
    # Only new artifacts are published. A failed worker cannot alter approved data.
    scratch = WORK / ('.scratch-' + uuid.uuid4().hex)
    scratch.mkdir()
    try:
        for path in state['inputs']:
            dst = scratch/path
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, dst)
        (scratch/'legacy').mkdir(exist_ok=True)
        shutil.copytree(DATA, scratch, dirs_exist_ok=True)
        shutil.copyfile(STATE, scratch/'human_review.yaml')
        before = inventory(scratch)
        log = scratch/'review'/f'{step}.log'
        log.parent.mkdir(exist_ok=True)
        worker(step, scratch, state['bcv'], log)
        after = inventory(scratch)
        if any(after.get(p) != h for p,h in before.items()) or load() != state:
            raise SystemExit('Reviewed data changed; no approval granted.')
        files = {p:h for p,h in after.items() if p not in before and p != '.review-run'}
        if len(files) < 2 or any(not (scratch/p).stat().st_size for p in files):
            raise SystemExit('Missing or empty step outputs. No approval granted.')
        for p in files:
            (DATA/p).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(scratch/p, DATA/p)
        state['history'].append(dict(step=step, status='pending', run=uuid.uuid4().hex,
                                     finished_at=now(), files=files))
        state['history'][-1]['digest'] = digest(state, len(state['history'])-1)
        save(state)
        print(log.read_text(encoding='utf8', errors='replace')[-1500:])
        print(f'STOP: step {step} pending human review. See {DATA}/review/{step}.log and {len(files)-1} outputs.')
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def release(state):
    if current(state) is not None:
        raise SystemExit('Final review incomplete')
    out = WORK/'delivery'
    if out.exists():
        raise SystemExit('Delivery exists. Refusing to overwrite.')
    shutil.copytree(DATA, out)
    for path in [*state['inputs'], STATE]:
        (out/path).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, out/path)
    code = out/'00script'
    shutil.copytree(SCRIPTS, code/'scripts', ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    for f in ('requirements.txt', 'SKILL.md', 'README.md'):
        shutil.copyfile(SKILL_ROOT/f, code/f)
    shutil.copyfile(SKILL_ROOT/'README.md', out/'README.md')
    shutil.copytree(SKILL_ROOT/'references', code/'references')
    shutil.copyfile(HERE/'workflow.py', code/'workflow.py')
    print('Copied approved run to', out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest='action', required=True)
    sub.add_parser('init').add_argument('--bcv', type=float, required=True)
    sub.add_parser('status')
    sub.add_parser('release')
    for action in ('run','approve','reject'):
        parser = sub.add_parser(action)
        parser.add_argument('step', choices=ORDER)
        if action != 'run':
            parser.add_argument('--reviewer', required=True)
            parser.add_argument('--comment', required=True)
    args = ap.parse_args()
    if args.action == 'init':
        return initialize(args.bcv)
    if not WORK.is_dir():
        raise SystemExit('Use init first.')
    lock = WORK/'.lock'
    try:
        lock.open('x').close()
    except FileExistsError:
        raise SystemExit('Another workflow invocation is active.')
    try:
        state = load()
        if args.action == 'status':
            return status(state)
        if args.action == 'release':
            return release(state)
        if args.action == 'run':
            return run(state, args.step)
        review(state, args.step, args.action, args.reviewer, args.comment)
    finally:
        lock.unlink(missing_ok=True)


if __name__ == '__main__':
    main()
