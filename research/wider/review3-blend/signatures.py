"""Audit logical gate descriptions for the fresh and historical native seeds."""
import json,sys
from design import HERE,WIDE,LOCK,digest,dump
sys.path.insert(0,str(WIDE/'joint-confirmation'))
from check_design import fingerprint, get_template

if __name__=='__main__':
    d=json.loads(LOCK.read_text())
    archive=set()
    for name,h in d['archived_sha256'].items():
        path=WIDE/name
        assert digest(path)==h
        archive.update((r['width'],r['seed']) for r in json.loads(path.read_text())['cases'])
    template=get_template()
    old={fingerprint(template,w,s) for w,s in archive}
    new={fingerprint(template,int(w),s) for w,seeds in d['seeds'].items() for s in seeds}
    assert len(new)==sum(map(len,d['seeds'].values())) and not old.intersection(new)
    dump(HERE/'signatures.json',dict(design_sha256=digest(LOCK),new_distinct=len(new),prior_distinct=len(old),overlap=0))
