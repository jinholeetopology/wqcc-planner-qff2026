"""Serve the WQCC native modular endpoint and magnetization on the local noisy Aer backend."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'joint-confirmation'))
from evaluate import build_inputs, counts, mag_indices, native, stream_seed
from replay import read_observable, sample_classes
from c2_reuse import estimate
from refinements import WEIGHT, refined_ledger

BUDGET = 12000


def serve(width, circuit_seed, sample_seed=20261129, *, policy="joint"):
    """A feasible graph cut serves J. Infeasibility serves shared direct at the same budget."""
    if policy not in ('joint','combined'):
        raise ValueError('Choose joint or combined.')
    if width not in (6,8) or not (0 <= circuit_seed < 2**31) or not (0 <= sample_seed < 2**32):
        raise ValueError('Use width 6 or 8, circuit seed in [0,2^31), sample seed in [0,2^32).')
    req, compiled, targets, cx, crossing, cut = build_inputs((width,circuit_seed,{},BUDGET))
    backend = native.AerSimulator(method='density_matrix', max_parallel_threads=1,
                                 noise_model=native.engine._noise_model(req.base.hardware,width))
    output = dict(width=width,circuit_seed=circuit_seed,sample_seed=sample_seed,
                  crossing_gates=crossing,compiled_direct_cx=int(cx),pilot_shots=0)
    if policy=='combined':
        output['policy']='combined'
    if cut is None:
        raw=counts(backend,compiled,BUDGET,stream_seed(width,circuit_seed,sample_seed))
        endpoint,magnetization=[read_observable(raw,terms) for terms in targets]
        output.update(action='shared_direct',endpoint_fragment_shots=0,
                      full_z_shots=sum(raw.values()),full_z_counts=raw)
    else:
        streams,polys,ledger=cut
        secondary=set(mag_indices(polys,width))
        primary=[i for i in range(len(ledger)) if i not in secondary]
        n_mag=sum(int(ledger[i]) for i in secondary)
        if policy=='combined':
            ledger,n_mag=refined_ledger(ledger,primary,secondary,polys[0],width)
        positive=sample_classes(backend,streams,ledger,primary,width,circuit_seed,sample_seed)
        stream_counts=[positive.get(i,0) for i in range(len(ledger))]
        endpoint=float(estimate([polys[0]],stream_counts,ledger)[0])
        raw=counts(backend,compiled,n_mag,stream_seed(width,circuit_seed,sample_seed,10000))
        magnetization=read_observable(raw,targets[1])
        if policy=='combined':
            direct_endpoint=read_observable(raw,targets[0])
            weight=WEIGHT[width]
            output.update(endpoint_fragment_estimate=endpoint,endpoint_from_full_z=direct_endpoint,
                          direct_parity_weight=weight,endpoint_mask=int(targets[0][0][1]))
            endpoint=(1-weight)*endpoint+weight*direct_endpoint
        output.update(action='joint_cut',endpoint_fragment_shots=sum(int(ledger[i]) for i in primary),
                      full_z_shots=sum(raw.values()),full_z_counts=raw,
                      endpoint_streams=[dict(stream=i,shots=int(ledger[i]),positive=positive[i]) for i in primary])
    output['physical_shots']=output['endpoint_fragment_shots']+output['full_z_shots']
    if output['physical_shots']!=BUDGET:
        raise RuntimeError('Incorrect physical-shot ledger')
    output.update(endpoint=endpoint,magnetization=magnetization)
    return output


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--width',type=int,choices=(6,8),required=True)
    parser.add_argument('--seed',type=int,required=True,help='Native modular generator seed')
    parser.add_argument('--sample-seed',type=int,default=20261129,help='Independent Aer sampling seed')
    parser.add_argument('--policy',choices=('joint','combined'),default='joint',
                        help='Default joint readout, or experimental reallocation plus fixed endpoint reuse')
    parser.add_argument('--output',type=Path,help='Optional JSON file with sufficient sampled counts and ledger')
    args=parser.parse_args()
    out=serve(args.width,args.seed,args.sample_seed,policy=args.policy)
    if args.output:
        args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('full_z_counts','endpoint_streams')}))


if __name__=='__main__':
    main()
