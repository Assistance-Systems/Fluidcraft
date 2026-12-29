import json,glob,os
for d in sorted(glob.glob('runs/*/reports.json')):
    n=d.split('/')[1]
    if n in('base_mesh','probe_across','t_across'): continue
    r={x['name']:x for x in json.load(open(d))}
    D=r['Drag force']
    print(n, 'step',D['step'],'latest %.1f mean_last_quarter %.1f min %.1f max %.1f'%(D['latest'],D['mean'],D['min'],D['max']), D['trend'], 'Cd %.4f'%r['Drag coefficient']['mean'])
    for k,v in r.items():
        if k.startswith('Drag by surface:'): print('   ',k,'%.1f'%v['mean'])
