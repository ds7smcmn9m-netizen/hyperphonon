"""Explore unspecified error profiles without changing the published model.

All target-matching results are explicitly compatibility fits, not independent
estimates of the true spectral edge or the authors' undisclosed error model.
"""
import argparse
import csv
import json
import math
from decimal import Decimal as D, localcontext
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student_t, norm

TARGET=np.array([.0687,.0007,.795,.004])
ROUNDING=np.array([.00005,.00005,.0005,.0005])


def shifted(mu,e0):
    with localcontext() as ctx:
        ctx.prec=90
        z=D(str(e0));m=[D(x) for x in mu]
        h=[sum((D(math.comb(n,j))*m[j]/(-z)**j for j in range(n+1)),D(0)) for n in range(16)]
        if any(x<=0 for x in h):raise ValueError('Nonpositive shifted moment.')
        ratios=np.array([float(h[n-1]/h[n]) for n in range(8,16)])
        return np.array([float(x) for x in h]),ratios


def gradient(h,F):
    return np.array([[((-1)**j)*((math.comb(n-1,j) if j<n else 0)-F[k]*math.comb(n,j))/h[n] for j in range(16)] for k,n in enumerate(range(8,16))])


def error_profile(mu,e0,p,alpha,exact_through):
    m=np.arange(16);scaled=np.array([float(D(x)/D(str(e0))**int(j)) for j,x in enumerate(mu)])
    logs=p*np.log(np.maximum(scaled,1e-300))+alpha*np.log(np.maximum(m,1))
    logs[:exact_through+1]=-np.inf
    return np.exp(logs-np.max(logs))


def regression(F,C,correlation=0):
    C=(1-correlation)*np.diag(np.diag(C))+correlation*C
    C=C/np.max(np.diag(C))
    eig,Q=np.linalg.eigh(C);floor=max(eig)*1e-12;clipped=np.maximum(eig,floor)
    W=(Q/np.sqrt(clipped)).T
    n=np.arange(8,16);x=10/n;X=np.column_stack([np.ones(8),x,x*x]);A=W@X;y=W@F
    U,s,Vt=np.linalg.svd(A,full_matrices=False);beta=Vt.T@((U.T@y)/s)
    at_bound=bool(beta[0]<1)
    if at_bound:beta=np.r_[1,np.linalg.lstsq(A[:,1:],y-A[:,0],rcond=None)[0]]
    residual=F-X@beta;r=W@residual;df=8-(2 if at_bound else 3)
    inverse=(Vt.T/(s*s))@Vt
    se0=math.sqrt(max(0,inverse[0,0]*(r@r)/df)) if not at_bound else float('nan')
    if correlation==0:
        leverage=np.sum(U*U,axis=1);loo=np.sqrt(np.mean((residual/np.maximum(1e-12,1-leverage))**2))
    else:loo=float('nan')
    return dict(a0=float(beta[0]),a1=float(10*beta[1]),a2=float(100*beta[2]),
                se_a0=se0,df=df,at_bound=at_bound,ratio_rmse=float(np.sqrt(np.mean(residual*residual))),
                loo_rmse=float(loo),covariance_condition=float(np.max(clipped)/np.min(clipped)),
                covariance_floor_applied=bool(np.min(eig)<floor),weight_dynamic_range=float(np.max(np.diag(C))/np.min(np.diag(C))))


def decorate(fit,e0,interval='student'):
    out=dict(fit);a0=out['a0'];gapratio=1-1/a0;omega=math.sqrt(max(0,e0*gapratio))
    q=student_t.ppf(.995,out['df']) if interval=='student' else norm.ppf(.995)
    half=q*out['se_a0']/a0**2
    omega_half=e0*half/(2*omega) if omega else float('nan')
    actual=np.array([gapratio,half,omega,omega_half]);res=(actual-TARGET)/ROUNDING
    out.update(E0=e0,interval=interval,gap_over_E0=gapratio,gap_energy=e0*gapratio,omega=omega,
               gap_ratio_ci99_half=half,omega_ci99_half=omega_half,
               max_rounding_error=float(np.max(abs(res))),target_score=float(np.sum(res*res)),
               matches_printed_values=bool(np.all(abs(res)<=1)))
    return out


def evaluate(mu,e0,p,alpha,exact_through=0,correlation=0,interval='student'):
    h,F=shifted(mu,e0);G=gradient(h,F);sigma=error_profile(mu,e0,p,alpha,exact_through);B=G*sigma;C=B@B.T
    fit=regression(F,C,correlation)
    return dict(p=float(p),alpha=float(alpha),exact_through=int(exact_through),correlation=float(correlation),**decorate(fit,e0,interval))


def write_csv(path,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('exact',type=Path);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    exact=json.loads(args.exact.read_text());mu=exact['runs'][-1]['moments'][:16];e0=9.1984
    h,F=shifted(mu,e0);G=gradient(h,F)
    rows=[]
    for mask in [0,2]:
        for p in np.linspace(0,1.5,61):
            for alpha in np.linspace(-3,3,49):
                sigma=error_profile(mu,e0,p,alpha,mask);B=G*sigma;fit=regression(F,B@B.T)
                for interval in ['student','normal']:
                    rows.append(dict(p=float(p),alpha=float(alpha),exact_through=mask,correlation=0,**decorate(fit,e0,interval)))
    rows.sort(key=lambda r:r['target_score']);write_csv(args.out/'weight-scan.csv',rows)
    primary=[r for r in rows if r['interval']=='student'];best=primary[0]
    print('Grid matches:',sum(r['matches_printed_values'] for r in rows),'of',len(rows),flush=True)
    # Refine only the declared p, alpha profile. Both interval targets are in
    # energy units; frequency targets follow algebraically from the same fit.
    def objective(v,mask):
        r=evaluate(mu,e0,v[0],v[1],mask)
        return [(r['gap_over_E0']-.0687)/.00005,(r['gap_ratio_ci99_half']-.0007)/.00005]
    refinements=[]
    for mask in [0,2]:
        candidates=sorted([r for r in primary if r['exact_through']==mask],key=lambda r:r['target_score'])
        for start in candidates[:3]:
            fit=least_squares(objective,[start['p'],start['alpha']],args=(mask,),bounds=([0,-3],[1.5,3]),xtol=1e-11,ftol=1e-11,gtol=1e-11,diff_step=1e-4)
            refinements.append(evaluate(mu,e0,*fit.x,mask))
    refinements.sort(key=lambda r:r['target_score']);chosen=refinements[0]
    near=[]
    for dp in [-.05,-.025,0,.025,.05]:
        for da in [-.25,-.125,0,.125,.25]:
            r=evaluate(mu,e0,chosen['p']+dp,chosen['alpha']+da,chosen['exact_through']);r.update(delta_p=dp,delta_alpha=da);near.append(r)
    write_csv(args.out/'nearby-profiles.csv',near)
    sensitivity=[]
    for case,pp,aa,mask in [('relative',1,0,0),('best_grid',best['p'],best['alpha'],best['exact_through']),('target_refined',chosen['p'],chosen['alpha'],chosen['exact_through'])]:
        for cutoff in [9.19835,9.198375,9.1984,9.198425,9.19845,9.198475220331002]:
            sensitivity.append(dict(case=case,change='E0_rounding' if cutoff!=9.198475220331002 else 'source_E0',**evaluate(mu,cutoff,pp,aa,mask)))
        for sigfig in [8,10,12,14,16]:
            rounded=[format(D(x),f'.{sigfig}g') for x in mu]
            sensitivity.append(dict(case=case,change='raw_moment_rounding',significant_digits=sigfig,**evaluate(rounded,e0,pp,aa,mask)))
        for corr in [0,.5,.95,1]:
            sensitivity.append(dict(case=case,change='ratio_correlation',**evaluate(mu,e0,pp,aa,mask,corr)))
    write_csv(args.out/'sensitivity.csv',sensitivity)
    weights=error_profile(mu,e0,chosen['p'],chosen['alpha'],chosen['exact_through']);B=G*weights;variance=np.sum(B*B,axis=1);w=1/variance;w/=max(w)
    write_csv(args.out/'best-residual-ratios-and-weights.csv',[dict(n=int(n),F=float(f),relative_inverse_variance=float(wi)) for n,f,wi in zip(range(8,16),F,w)])
    # Check the equal-weight baseline with the exact-arithmetic ratio sequence.
    baseline=decorate(regression(F,np.eye(8)),e0)
    shifted_rows=[dict(n=n,h=float(v),F=1 if n==0 else float(h[n-1]/h[n])) for n,v in enumerate(h)]
    write_csv(args.out/'exact-shifted-moments.csv',shifted_rows)
    summary=dict(fixed_parameters=dict(p=3,q=7,k=1,mass=1,eta=0,E0=e0,moment_range=[8,15],polynomial_degree=2,confidence=.99),
                 scan=dict(p_values=61,alpha_values=49,p_range=[0,1.5],alpha_range=[-3,3],exact_moment_masks=[0,2],intervals=['residual-scaled Student-t','residual-scaled Gaussian'],total=len(rows)),
                 matches=sum(r['matches_printed_values'] for r in rows),student_matches=sum(r['matches_printed_values'] for r in primary),
                 baseline_equal=baseline,baseline_relative=evaluate(mu,e0,1,0),best_grid=best,best_refined=chosen,refinements=refinements,
                 student_gap_range=[min(r['omega'] for r in primary),max(r['omega'] for r in primary)],
                 nearby_omega_range=[min(r['omega'] for r in near),max(r['omega'] for r in near)],
                 nearby_ci_range=[min(r['omega_ci99_half'] for r in near),max(r['omega_ci99_half'] for r in near)],
                 min_raw_loo=sorted(primary,key=lambda r:r['loo_rmse'])[:3],
                 interpretation='Target-conditioned compatibility scan; no error profile or error scale was supplied by the authors. Correlated-ratio cases change the diagonal fitting convention and are sensitivity checks, not a claim of author intent.')
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
