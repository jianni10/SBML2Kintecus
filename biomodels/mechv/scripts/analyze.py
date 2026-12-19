"""analyze.py -- read every runs/<ID>/console.log from Kintecus -MECHV and classify the four case types
(Kintecus manual chapter 10). Writes mechv_results_20261215.csv and prints a summary.
Case 1: microscopic reversibility / rate-constant consistency (Wegscheider)
Case 2: first rho-reduction finds illegal irreversible loop(s)
Case 3: second rho-reduction finds illegal irreversible loop(s)
Case 4: linear programming finds illegal irreversible loop(s)"""
import os, re, json, csv, glob, collections, sys
sys.path.insert(0, '/home/claude/mechv_old/mechv_results/scripts')
import mechv_parse as MP

ANSI = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]")
info = json.load(open('/home/claude/mechv2/pack_info.json'))
rows = []
for d in sorted(glob.glob('/home/claude/mechv2/runs/BIOMD*')):
    mid = os.path.basename(d)
    v = ANSI.sub('', open(f'{d}/console.log', encoding='latin-1', errors='replace').read())
    open(f'{d}/view.txt', 'w', encoding='latin-1').write(v)
    r = MP.parse(d)
    model = open(f'{d}/MODEL.DAT', encoding='latin-1', errors='replace').read().split('\n')
    is_user = lambda n: 0 < n <= len(model) and 'USER' in model[n - 1].upper()
    # Case 1 loops: each "rxn#, line [reverse line]" entry
    c1 = r.get('c1_failures', 0) or 0
    c1_user = 0
    blocks = re.findall(r"in your MODEL spreadsheet\s*\n((?:\s*\d+\s*,\s*\d+\s*\[\s*\d+\s*\]\s*\n)+)",
                        MP.section(v, 'Performing Microscopic Reversibility', 'Adding in an additional') or
                        MP.section(v, 'Performing Microscopic Reversibility', 'There are NO additional') or
                        MP.section(v, 'Performing Microscopic Reversibility', None))
    for blk in blocks:
        pairs = re.findall(r"\d+\s*,\s*(\d+)\s*\[\s*(\d+)\s*\]", blk)
        if any(is_user(int(a)) or is_user(int(b)) for a, b in pairs):
            c1_user += 1
    ended = 'Ending mechanism validation' in v or 'There are NO additional irreversible reactions' in v
    sz0 = re.search(r"Error(\(part2\))?: sz=0", v) is not None
    fatal = re.search(r"FATAL\s+Error\s*#\s*(\d+)", v, re.I)
    cases = []
    if c1 > 0: cases.append(1)
    if r.get('c2'): cases.append(2)
    if r.get('c3'): cases.append(3)
    if r.get('c4'): cases.append(4)
    secs = float(open(f'{d}/secs.txt').read()) if os.path.exists(f'{d}/secs.txt') else None
    rel = open(f'{d}/deck.log').read().strip() if os.path.exists(f'{d}/deck.log') else ''
    if ended:
        status = 'completed'
    elif sz0:
        status = 'stopped: Kintecus message "sz=0, should i stop here with reaction network that has all loops?"' + \
                 (' (in the full-mechanism analysis)' if '(part2)' in v else '')
    elif fatal:
        status = f'stopped: FATAL Error #{fatal.group(1)}'
    elif secs and secs >= 899:
        status = 'stopped: did not finish within 900 s'
    else:
        status = 'stopped: out of memory (killed at about 6 GB)'
    rows.append(dict(
        id=mid, reaction_lines=info[mid]['lines'], user_lines=info[mid]['user_lines'], status=status,
        seconds=round(secs, 1) if secs else '', cases=','.join(map(str, cases)), n_cases=len(cases),
        case1_loops=c1, case1_loops_with_user_lines=c1_user,
        case1_skipped=('yes (invalid loops)' if r.get('c1_skipped') else ''),
        no_reversible=('yes' if r.get('no_reversible') else ''),
        case2_loops=r.get('c2_loops', 0), case3_loops=r.get('c3_loops', 0), case4_loops=r.get('c4_loops', 0),
        lp_may_be_incomplete=('yes' if r.get('lp_incomplete') else ''),
        constants_released=rel.split('released', 1)[-1].strip() if 'released' in rel else ''))

keys = list(rows[0])
with open('/home/claude/mechv2/mechv_results_20261215.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
st = collections.Counter(r['status'].split(':')[0] for r in rows)
done = [r for r in rows if r['status'] == 'completed']
print(len(rows), 'models;', dict(st))
print('completed:', len(done), '| no violation:', sum(r['n_cases'] == 0 for r in done))
for k in (1, 2, 3, 4):
    print(f'  case {k}:', sum(str(k) in r['cases'].split(',') for r in rows))
print('  case 1 with every loop through USER lines:',
      sum(r['case1_loops'] > 0 and r['case1_loops_with_user_lines'] == r['case1_loops'] for r in rows))
print('  combos:', collections.Counter(r['cases'] or 'none' for r in rows).most_common(12))
print('  partial results among stopped:', [(r['id'], r['cases']) for r in rows if r['status'] != 'completed'])
