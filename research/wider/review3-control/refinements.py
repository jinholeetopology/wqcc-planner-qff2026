"""The fixed joint-readout refinements evaluated after the reviewer response."""
from collections import Counter
import numpy as np

SCALE = {6: .75, 8: .625}
WEIGHT = {6: .08, 8: 0.}

def refined_ledger(full, indices, secondary, endpoint_terms, width):
    nmag=sum(int(full[i]) for i in secondary)
    goal=round(nmag*SCALE[width])
    extra=nmag-goal
    base=np.asarray(full,dtype=int)[indices]
    # Allocate freed shots by largest remainder in the original stable class order.
    share,residue=np.divmod(base*extra,int(sum(base)))
    missing=extra-int(sum(share))
    share[np.argsort(-residue,kind='stable')[:missing]]+=1
    ledger=np.array(full,copy=True)
    ledger[indices]+=share
    floor=max(2,max(max(Counter(word).values(),default=0) for _,word in endpoint_terms))
    assert min(ledger[indices])>=floor and sum(ledger[indices])+goal==sum(full)
    return ledger,goal
