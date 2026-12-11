"""Reconcile all finite tables with the directed-check logs. No external libraries."""
import csv
from pathlib import Path
import re
import sys
from decimal import Decimal as D

base=Path(__file__).resolve().parent
checks=base/'checks'


def get(name):
    return (checks/(name+'.txt')).read_text().splitlines()


def write(name, rows):
    dest=base/name
    data=''.join(','.join(row)+'\n' for row in rows)
    if '--test' in sys.argv:
        if dest.read_text()!=data:
            raise ValueError('different table: '+str(dest))
    else:
        dest.write_text(data)


def callcheck(test):
    if not test:
        raise ArithmeticError('finite tables disagree')


def main():
    grid = {}
    for x in csv.DictReader(get('full_grid')):
        callcheck(max(D(x['upper_forward']),D(x['upper_reverse']))<D(x['delta']))
        if x['delta']=='1e-8':
            grid[x['sigma'],x['K']]=x['epsilon']
    lower = {}
    for s,prog in [('1','top_two'),('2','scores')]:
        for line in get(prog):
            if not line.startswith('K='):
                continue
            k,eps=re.match(r'K=\s*(\d+), epsilon=([0-9.]+),',line).groups()
            callcheck(D(line.split('[')[1].split(',')[0])>D('1e-8'))
            lower[s,k]=eps
    maxstat = {}
    for line in get('binned_max')[2:]:
        if line.startswith('PASS'):
            continue
        sig,k,eps,pub,ours,cut,cert=line.split(',')
        callcheck(D(cert)>D('1e-8'))
        maxstat[sig,k]=eps
    out=[['T','K','sigma','delta','reference_lower','reference_upper','max_statistic_lower',
          'new_lower','exchange_upper','poisson_upper','gaussian_cap','combined_upper','upper_source']]
    wins=0
    gains=0
    with (base/'mausberg-table-I.csv').open() as f:
        for row in csv.DictReader(f):
            T,k,s,delta,l,r=(row[x] for x in ('T','K','sigma','delta','reference_lower','reference_upper'))
            poisson,cap=row['poisson_upper'],row['deterministic_upper']
            lo=lower.pop((s,k))
            ms=maxstat.pop((s,k))
            hi=grid.pop((s,k))
            own=D(hi)<D(r)
            wins+=int(own)
            gains+=int(D(ms)<D(lo))
            end=min(D(hi),D(r),D(cap))
            source='full_grid.py' if own else 'Mausberg'
            callcheck(D(cap)>end or source=='cap')
            callcheck(D(l)<=D(ms)<=D(lo)<end and T=='1000' and delta=='1e-8')
            out.append([T,k,s,delta,l,r,ms,lo,hi,poisson,cap,hi if own else r,source])
    callcheck(wins==7 and gains==11 and not lower and not grid and not maxstat and len(out)==13)
    write('benchmarks.csv',out)
    import json
    fs=json.loads((checks/'fsdata.json').read_text(), parse_float=str)
    archived_lower={('10000',str(D(r['sigma']).normalize())):r['shuffle_lower'] for r in fs['fig1']['rows']}
    archived_lower.update({('1000',str(D(r['sigma']).normalize())):r['likelihood_ratio_lower']
                           for r in fs['fig2']['rows']})
    archived_upper={('1000',str(D(r['sigma']).normalize())):r['shuffle_upper'] for r in fs['fig2']['rows']}
    grid={}
    for line in get('full_grid')[1:]:
        t,k,s,delta,eps,*rest=line.split(',')
        if delta=='1e-6':
            callcheck(t=='1000' and k=='1')
            grid[t,str(D(s).normalize())]=eps
    out=[['T','sigma','delta','archived_FS_upper','archived_FS_lower','exchange_upper','grid_upper','gaussian_cap','smallest_upper']]
    lines=get('calibrate')
    for line in lines[3:-1]:
        t,s,fs_up,u,g,c,reverse,*bounds=line.split()
        callcheck(D(c)==min(D(g),D(u)) and D(reverse)<=D(u))
        key=(t,str(D(s).normalize()))
        gr=grid.pop(key,'')
        best=min(D(x) for x in (u,g,gr) if x)
        out.append([t,s,'1e-6',fs_up,archived_lower[key],u,gr,g,str(best)])
    prefix='Gaussian cap at sigma 2: '
    callcheck(lines[-1].startswith(prefix) and list(grid)==[('1000','2')])
    cap2=lines[-1][len(prefix):]
    gr=grid.pop(('1000','2'))
    out.append(['1000','2','1e-6',archived_upper['1000','2'],archived_lower['1000','2'],'',gr,cap2,str(min(D(gr),D(cap2)))])
    callcheck(len(out)==14 and sum(D(row[5])<D(row[3]) for row in out[1:] if row[5])==7)
    callcheck(all(D(row[4])<D(row[8]) for row in out[1:]))  # archived lower values lie below every certified upper value
    write('one-pass-comparison.csv',out)
    print('12 matched shuffle intervals and 13 one-pass comparisons agree with the logs.')
    print('Upper: exchange smaller in 7 of 12. Lower: new statistic larger than the maximum statistic in 11 of 12.')


if __name__=='__main__':
    main()

