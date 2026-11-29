"""Write the compact exploratory factorial contrast."""
import json
from design import HERE
s=json.loads((HERE/'combined.json').read_text())['summary']
six,eight=s['6'],s['8']
def cell(a):
    l,h=a['interval']
    return f"{a['gap']*1e6:+.1f} $[{l*1e6:+.1f},{h*1e6:+.1f}]$"
text=r'''\paragraph{Do the two refinements add?}
On the same 64 circuits per width used to test reallocation, we crossed frozen shot scaling with the frozen parity weight without refitting. This secondary analysis was specified after the stand-alone results. Each feasible six-qubit case uses the exact endpoint variance on its new integer ledger and $(1-d^2)/N_A$ for the parity variance on the reduced full-width stream. Let $v_A,v_J$ be fragment endpoint variances after and before reallocation, $N_A,N_J$ the associated joint counts, and $R_{A,\lambda}$ the combined risk. Subtracting the two single-change gains from the combined gain in signed risk units gives the interaction
\[
  R_{A,\lambda}-R_{J,\lambda}-R_{A,0}+R_{J,0}
   =\tfrac12\big((1-\lambda)^2-1\big)(v_A-v_J)
     +\tfrac12\lambda^2(1-d^2)(N_A^{-1}-N_J^{-1})\ge0 .
\]
The allocation increases endpoint class counts and reduces the number of joint records. Conditional on the enlarged endpoint samples, randomly thinning each class back to its old size averages to the complete symmetric estimator on the enlarged samples. Total variance therefore gives $v_A\le v_J$. Both terms are nonnegative for $0\le\lambda\le1$. The table reports combined-minus-comparator gaps in $10^{-6}$ two-target MSE with descriptive, unadjusted paired 95\% $t$ intervals. All direct fallbacks remain in the averages.
\begin{center}\small\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}lrrr@{}}\toprule
Qubits & Versus original joint & Versus blend only & Versus reallocation only\\\midrule
'''
for w,v in [(6,six),(8,eight)]:
    text+=str(w)+' & '+' & '.join(cell(v['comparisons'][k]) for k in ('joint','blend','reallocated'))+r'\\'+'\n'
text+=r'''\bottomrule\end{tabular}\end{center}
'''
text+=f"The combined MSE was {six['means']['combined']:.7f} at six qubits and {eight['means']['combined']:.7f} at eight. The six-qubit interaction cost {six['nonadditivity']*1e6:.2f} in the same gap units. At eight qubits the combined rule is exactly reallocation because its parity weight is zero. "
comp=six['comparisons']['reallocated']
if comp['interval'][0]<=0<=comp['interval'][1]:
    text+='At six qubits this panel leaves the benefit of blending after reallocation unresolved. '
text+=r'The local serving adapter exposes this paired refinement with \texttt{--policy combined}. Its default remains the no-pilot joint rule.'+'\n'
(HERE/'combined.tex').write_text(text)
