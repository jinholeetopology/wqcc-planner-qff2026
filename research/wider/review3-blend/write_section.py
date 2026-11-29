"""Populate the English section from the archived results."""
import json
from design import HERE

def main():
    archive=json.loads((HERE/'summary.json').read_text())
    sig=json.loads((HERE/'signatures.json').read_text())
    six,eight=[archive['results'][k] for k in ('6','8')]
    lo,hi=six['ci95'];bl,bh=six['bootstrap95']
    result=(r'\subsection{Using the existing joint records for endpoint parity}\label{sec:review-blend}'+'\n'
        r'Reviewer 3 observed that each magnetization bitstring contains both bits of the logical endpoint observable. Let $\widehat c$ be the fragment reconstruction, $\widehat d_N$ the mean endpoint parity in the $N$ existing joint records, and $\widehat m$ the unchanged magnetization estimate. The new endpoint estimator is $(1-\lambda)\widehat c+\lambda\widehat d_N$. The processing uses the logical observable mask carried through compilation. The two candidate estimators share a single serving ledger of 12,000 shots, with no pilot.'+'\n\n'
        r'\paragraph{Finite-budget criterion.} Let $z$ be the ideal endpoint, $c,d$ the two noisy means, $v_c,v_d$ the two endpoint variances, and $\gamma=\operatorname{Cov}(\widehat c,\widehat d_N)$. For independent all-$Z$ records, $v_d=(1-d^2)/N$. Define $h=v_c-(c-z)(d-c)$ and $a=v_c+v_d+(d-c)^2$. Expanding the squared endpoint bias and variance gives the following change in the equally weighted two-target MSE.'+'\n'
        r'\[\Delta_\lambda=-\lambda h+\tfrac12\lambda^2a+\lambda(1-\lambda)\gamma.\]'+'\n'
        r'The fragment and full-width streams are independent under the stationary model, so $\gamma=0$. Correlation between $\widehat d_N$ and $\widehat m$ is allowed, because the loss sums marginal MSEs. The physical endpoint fragment classes are disjoint from the full-width stream. For $a>0$ and positive $\lambda$ the blend wins exactly when $2h>\lambda a$ under stream independence. Infeasible cuts use shared direct and have zero gap. The optimum constant weight on a development distribution is the projection of $\overline h/\overline a$ onto $[0,1]$ for $\overline a>0$. Label access is confined to development and scoring.'+'\n\n'
        r'\paragraph{Prospective test.} We accepted the reviewer weights of 0.08 at six qubits and zero at eight before scoring any fresh circuits. Our independent reconstruction of the earlier 256-per-width training fit recovered unconstrained weights 0.07957 and $-0.20681$. The Section~\ref{sec:joint-replication} archive gave a gap of $-19.91\times10^{-6}$ MSE and a paired standard deviation of $127.07\times10^{-6}$ at six qubits. A two-sided normal approximation at level .05 required 428 seeds for 90\% power at that observed effect. We fixed 512 new six-qubit seeds and 32 new eight-qubit identity controls, kept all fallbacks, and used the existing graph partitions and no-pilot joint ledgers. The sole inferential contrast is the six-qubit blend minus the unblended joint estimator. The eight-qubit arm implements an algebraic identity.'+'\n\n')
    result+=r'\begin{center}\small\begin{tabular}{@{}lrrrrr@{}}\toprule Qubits & Seeds & Feasible & Joint MSE & Reused parity MSE & Lower / equal / higher\\\midrule'+'\n'
    for w,v in [(6,six),(8,eight)]:
        result+=f"{w} & {v['n']} & {v['feasible']} & {v['joint']:.7f} & {v['blend']:.7f} & {v['wins']} / {v['ties']} / {v['losses']}"+r'\\'+'\n'
    result+=r'\bottomrule\end{tabular}\end{center}'+'\n'
    result+=(f"At six qubits the mean difference was {six['paired_difference']*1e6:+.2f}, a {abs(six['percent']):.3f}"+(r'\% reduction' if six['percent']<0 else r'\% increase')+
             f". Its paired 95\\% $t$ interval was $[{lo*1e6:+.2f},{hi*1e6:+.2f}]$ and its 19,999-resample seed bootstrap interval was $[{bl*1e6:+.2f},{bh*1e6:+.2f}]$, in units of $10^{{-6}}$ MSE. "
             f"After the one-half target weighting, the mean squared-bias change was {six['mean_bias_change']*1e6:+.2f} and the mean variance change was {six['mean_variance_change']*1e6:+.2f} in the same units. "
             f"All {sig['new_distinct']} new logical gate lists were distinct and disjoint from the {sig['prior_distinct']:,} prior native gate lists. "
             f"On the first four feasible seeds of each width, both postprocessors used identical recorded shots. Independent bit decoding reproduced the direct parity and magnetization from each shared histogram. The eight new Aer runs used {archive['raw_shots']:,} physical simulator shots in total. We also checked {archive['archived_replays']} earlier sampled joint runs. These two-target risk estimates integrate finite-shot sampling in the specified noise model. The raw runs verify execution and accounting."+'\n\n')
    if hi<0:
        result+=('The prespecified six-qubit comparison reproduces an average accuracy improvement under this stationary generator. The eight-qubit equality follows by construction and supplies no evidence about the best hardware weight.\n\n')
    else:
        result+=('The fresh six-qubit contrast does not establish improvement at the prespecified precision. The eight-qubit parity equality follows by construction.\n\n')
    if six['paired_difference']<0:
        result+=(r'\paragraph{Sensitivity before a hardware claim.} If only the covariance between the two endpoint estimators changes, keeping their marginal means and variances fixed, the mean gain survives exactly for $\overline\gamma<-\overline\Delta_\lambda(0)/[\lambda(1-\lambda)]$. '
          f"The six-qubit covariance threshold is {six['fixed_marginal_covariance_tolerance']:.6f}. A common upper bound on the correlation below {six['fixed_marginal_corr_tolerance']:.3f} suffices with those same marginals. "
          r'If only the reference endpoint shifts by $e$, the gap changes by $-\lambda e(d-c)$ per feasible circuit. For independently signed reference errors bounded by $\epsilon$, the sharp mean surcharge is $\lambda\epsilon\,\overline{|d-c|}$ with zero for fallbacks. '
          f"The six-qubit break-even reference radius is {six['ideal_radius_tolerance']:.4f}. These are conditional sensitivity calculations. Calibration changes can move both biases and both variances. Testing the weight across actual IQM calibration blocks requires paired measurements there. The accompanying Lean check verifies the covariance and reference identities over rational inputs."+'\n')
    (HERE/'section.tex').write_text(result)
if __name__=='__main__':main()
