"""Exercise separate serving calls, both weights, integer accounting, and direct fallback."""
import json
from serve import HERE,serve
from refinements import SCALE,WEIGHT

def main():
    cases=[]
    for name in ('serve-demo-6.json','serve-demo-8.json','serve-demo-8-fallback.json'):
        old=json.loads((HERE/name).read_text())
        w,s=old['width'],old['circuit_seed']
        out=serve(w,s,old['sample_seed'],policy='combined')
        assert out['physical_shots']==12000 and out['pilot_shots']==0
        assert sum(out['full_z_counts'].values())==out['full_z_shots']
        if old['action']=='shared_direct':
            assert out['action']=='shared_direct' and out['endpoint_fragment_shots']==0
            assert {int(k):v for k,v in old['full_z_counts'].items()}==out['full_z_counts']
            assert old['magnetization']==out['magnetization'] and old['endpoint']==out['endpoint']
        else:
            assert old['endpoint_fragment_shots']<out['endpoint_fragment_shots']
            assert out['full_z_shots']==round(SCALE[w]*old['full_z_shots'])
            assert out['full_z_shots']+sum(r['shots'] for r in out['endpoint_streams'])==12000
            p=sum(v*(-1)**((int(k)&out['endpoint_mask']).bit_count()%2) for k,v in out['full_z_counts'].items())/out['full_z_shots']
            assert abs(p-out['endpoint_from_full_z'])<1e-14
            assert abs(out['endpoint']-((1-WEIGHT[w])*out['endpoint_fragment_estimate']+WEIGHT[w]*p))<1e-14
        cases.append(out)
    # Default must replay the baseline at both widths including direct fallback.
    for old_name,r in zip(('serve-demo-6.json','serve-demo-8.json','serve-demo-8-fallback.json'),cases,strict=True):
        original=json.loads((HERE/old_name).read_text())
        old=json.loads(json.dumps(serve(r['width'],r['circuit_seed'],r['sample_seed'])))
        assert old==original
    (HERE/'combined-serving-check.json').write_text(json.dumps(dict(cases=cases,default_regression='Identical to three frozen examples'),indent=2)+'\n')

if __name__=='__main__':main()
