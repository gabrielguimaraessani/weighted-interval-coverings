"""Validate the archived results, optionally rerun every experiment from scratch."""
import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from contacts import witness
from counts import RULES
from crossing import run as crossing
from quadratico import Quad as Q
from summarize import summarize, predict
from upper import run as upper

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / 'results'


def get(name):
    return json.loads((RESULTS/name).read_text(encoding='utf-8'))


def tab(name):
    with (RESULTS/name).open(encoding='utf-8', newline='') as f:
        return list(csv.reader(f))


def check():
    top = upper()
    assert top == get('upper.json')
    assert sorted(r for rec in top for r in rec['m_mod_32']) == list(range(32))
    assert crossing() == get('crossing.json')
    contacts = get('contacts.json')
    assert witness() == contacts['witness']
    scans = contacts['scans']
    assert [(s['m'],s['pairs'],s['direct']) for s in scans] == [(338,145,145),(1000,476,473)]
    assert [e['q'] for e in scans[1]['exceptions']] == [27,31,41]
    assert [e['single_cell_bridges'] for e in scans[1]['exceptions']] == [[198],[254,255],[423,424]]
    print('PASS  12 polynomial sweeps, two crossings and the labelled interval example')
    data = get('bands.json')
    rows = summarize(data)
    assert [(r[0],r[1]) for r in rows] == [(m,w) for m in range(84,402) for w in RULES]
    assert all(r[-1] == 1 for r in rows)
    records = {(r['m'],r['rule']):r for r in data['cases']}
    assert tab('window.csv') == [['m',*RULES]] + [
        [str(m),*[str(records[m,w]['count']) for w in RULES]] for m in range(84,402)]
    # Derive the low count and the peak component endpoint directly from the union.
    counts = []
    for (m,w),case in records.items():
        Q.corpo(case['D'])
        rho,t,extra,total = predict(m,w)
        P = (m*m+8*m+18)//64
        K = m//2
        def Y(i):
            return Q((m+2*i*(m-i))**2,0,16*m*(m+2))
        left = Y(24)**3
        endpoint = (P-(2 if rho<=19 else 1))**2*Y(K)
        bands = [(Q(*u), Q(*v)) for u,v in case['bands']]
        (index,) = [k for k,(a,b) in enumerate(bands) if a<=left<=b]
        assert bands[index][1] == endpoint and endpoint>=Y(K)**3
        assert len(bands)-index-1 == t and index+1 == 4+extra
        assert len(bands) == total
        counts.append((m,total))
    hist = [[sum((m < 338)==before and b==size for m,b in counts) for size in range(5,10)]
            for before in (True,False)]
    assert hist == [[192,236,266,560,16],[60,100,140,20,0]]
    print('PASS  1590 cases, all endpoints ordered, peak cutoffs, low and upper counts, histograms')
    for m in range(84,402):
        base = records[m,'214']['bands']
        assert all(records[m,w]['bands']==base for w in RULES[:4])
        last = records[m,'244']['bands']
        if m<=337 and m%2:
            assert base == last[:3]+[[last[3][0],last[4][1]]]+last[5:]
        else:
            assert base == last
        if m>=338:
            assert records[m-32,'244']['count'] == len(base) + int(m<370)
    example = records[337,'244']['bands']
    values = get('crossing.json')[0]
    assert example[3][1]==values['L3'] and example[4][0]==values['U2']
    print('PASS  complete band lists across rules, 127 splits and both plotted blocks')
    sample = get('counts_sample.json')
    direct = summarize(sample,'sample')
    assert all(records[case['m'],case['rule']] == case for case in sample['cases'])
    assert tab('counts_sample.csv')[1:] == [list(map(str,r)) for r in direct]
    print('PASS  direct and joint enumeration agree at every endpoint in the 22-case sample')


def full(workers):
    def run(name,*args):
        print('Running',name,*args,flush=True)
        return subprocess.check_output([sys.executable,'-B',str(ROOT/'experiments'/name),*args],
                                       cwd=ROOT,encoding='utf-8')
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'bands.json'
        out = run('window.py','--workers',str(workers),'--endpoints',str(path))
        assert list(csv.reader(out.splitlines())) == tab('window.csv')
        assert json.loads(path.read_text(encoding='utf-8')) == get('bands.json')
        sample = run('counts.py','--sample','--workers',str(workers))
        assert json.loads(sample) == get('counts_sample.json')
        path.write_text(sample,encoding='utf-8')
        result = run('summarize.py',str(path),'--expect','sample')
        assert list(csv.reader(result.splitlines())) == tab('counts_sample.csv')
        for name in ['upper','crossing','contacts']:
            assert json.loads(run(name+'.py')) == get(name+'.json')
    print('PASS  all archived CSV and JSON results reproduced')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O to keep assertions active.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='also recompute all archived results')
    parser.add_argument('--workers',type=int,default=1)
    args = parser.parse_args()
    if args.workers<1:
        parser.error('workers must be positive')
    check()
    if args.full:
        full(args.workers)
