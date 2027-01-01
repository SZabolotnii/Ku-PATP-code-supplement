"""Run in the supplement root after R/17 through R/20, then pdflatex results.tex."""
import csv
from pathlib import Path
def rows(file):
    with open('R/results/'+file+'.csv') as f:
        return list(csv.DictReader(f))
risk=rows('calibration_risk')
pairs=rows('calibration_pairs')
diag=rows('calibration_diagnostics')
names=list(dict.fromkeys(r['law'] for r in risk))
data={(r['law'],r['N'],r['method']):float(r['relative']) for r in risk}
diff={(r['law'],r['N'],r['contrast']):(float(r['delta']),float(r['mcse'])) for r in pairs}
def row(values):
    return ' & '.join(map(str,values))+r' \\'+'\n'
def group(law):
    return [r['N'] for r in diag if r['law']==law]
def contrast(x,se):
    return f'{x:+.4f} ({se:.4f})'
s=r'''\documentclass[a4paper,10pt]{article}
\usepackage[margin=19mm]{geometry}
\usepackage{booktabs,xcolor,amsmath}
\definecolor{ink}{HTML}{174763}
\setlength{\parindent}{0pt}
\setlength{\tabcolsep}{4pt}
\renewcommand{\arraystretch}{1.19}
\newcommand{\heading}[1]{{\color{ink}\large PATP for symmetric errors\par}\medskip{\Large\bfseries #1\par}\bigskip}
\begin{document}
\heading{S1. Risk on independent evaluation samples}
Each entry is $N\,\mathrm{MSE}/c_2$ from 4000 paired repetitions. The training and evaluation samples each contain $N$ observations. Only the evaluation sample enters the mean, median and Huber estimates. All PATP columns use one update. Low and High use the lower and upper admissible grid endpoints. Known uses population weights and the population grid optimum. Fixed estimates the weights at that optimum. Adaptive estimates both on the training sample. See Section 6.4 of the article.
\begin{center}\small
\begin{tabular}{lrrrrrrrrr}\toprule
Law & $N$ & Mean & Median & Huber & Low & High & Known & Fixed & Adaptive\\\midrule
'''
for law in names:
    for i,n in enumerate(group(law)):
        s+=row([law if i==0 else '',n]+[f'{data[law,n,m]:.4f}' for m in ['mean','median','Huber','low','high','oracle','fixed','adaptive']])
    s+=r'\addlinespace[4pt]'
s+=r'''\bottomrule\end{tabular}\end{center}
The admissible grid runs from 0.05 to 0.95 in increments of 0.05 with 0.50 excluded. For Student-$t(3)$ it stops at 0.75. For Gaussian errors all powers tie in the population and the reference is 0.05. The CSV files give bias, simulation errors and unscaled MSE.
\newpage
\heading{S2. Paired changes in normalized risk}
Weights is Fixed minus Known. Selection is Adaptive minus Fixed. The final column compares Adaptive with Huber. Positive differences favour the second rule. Parentheses give the standard deviation of within-pair differences divided by $\sqrt{4000}$. These are simulation diagnostics. Rare events can dominate squared loss for heavy tails, especially for Student-$t(3)$.
\begin{center}\small
\begin{tabular}{lrrrr}\toprule
Law & $N$ & Weights & Selection & Adaptive minus Huber\\\midrule
'''
for law in names:
    for i,n in enumerate(group(law)):
        s+=row([law if i==0 else '',n]+[contrast(*diff[law,n,m]) for m in ['weights','selection','Huber']])
    s+=r'\addlinespace[4pt]'
s+=r'''\bottomrule\end{tabular}\end{center}
These contrasts compare specific procedures. The asymptotically optimal power need not minimize finite-sample risk. Pairing uses the same working observations for all estimates and the same calibration sample for all fitted coefficients.
\newpage
\heading{S3. Student distributions and the collision}
\textbf{Student-$t(3)$ and admissibility.} We replayed the 16\,000 iterative fits per size in Table 3 and removed the four inadmissible grid points. Outside is the percentage of full-grid selections above 0.75. The difference is restricted minus full. Only the restricted grid satisfies the grid-wide moment condition for this law.
\begin{center}
\begin{tabular}{rrrrrr}\toprule
$N$ & Outside (\%) & Full & Restricted & Difference & Paired s.e.\\\midrule
'''
for r in rows('t3_control'):
    s+=row([r['N'],f"{100*float(r['outside']):.4f}"]+[f'{float(r[k]):.7f}' for k in ['full','restricted','difference','paired_mcse']])
s+=r'''\bottomrule\end{tabular}\end{center}
\bigskip
\textbf{Student-$t(5)$ and the logarithmic coordinate.} We used 4000 independent training and evaluation pairs per size. The grid estimator uses the best population point, $\alpha=0.45$. Both estimators learn weights on the training sample. Log uses $x\log|x|$. The mean is the rank-one reduction at the collision. Entries are normalized risks. The difference is Log minus Grid.
\begin{center}\small
\begin{tabular}{rrrrrrr}\toprule
$N$ & Mean & Median & Huber & Grid & Log & Difference (s.e.)\\\midrule
'''
t5=rows('midpoint')
for n in group(names[0]):
    z={a['method']:a for a in t5 if a['N']==n}
    s+=row([n]+[f"{float(z[m]['relative']):.5f}" for m in ['mean','median','Huber','grid','log']]+[f"{float(z['log']['paired']):+.5f} ({float(z['log']['paired_se']):.5f})"])
s+=r'''\bottomrule\end{tabular}\end{center}
\bigskip
\textbf{Numerical conditioning.} Entries are median spectral condition numbers of the two-column sample correlation matrix. The logarithmic scale is one. Changing this scale preserves the span but can change the condition number. At the raw collision the two identical columns have rank one in all 20\,000 training samples.
\begin{center}
\begin{tabular}{rrr}\toprule
$N$ & Grid & Log\\\midrule
'''
for n in group(names[0]):
    z={a['method']:a for a in t5 if a['N']==n}
    s+=row([n]+[f"{float(z[m]['median_cond']):.2f}" for m in ['grid','log']])
s+=r'''\bottomrule\end{tabular}\end{center}
The population minimum in Corollary 4.3a concerns a limiting variance. The empirical differences vary with $N$. For example, at $N=50$ Huber had lower risk than either learned two-column estimate.
\end{document}'''
Path('results.tex').write_text(s)
