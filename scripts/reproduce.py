"""Reproduce paper aggregates and engineering budgets from frozen scores.

No new fault injection or raw-data model fitting is performed.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.revision_validation import interval
ID=['source','part','onset_s','window_s']

def crossing(resistance,fraction):
    """First downward 50% crossing from strongest short, linear R interpolation.

    Always retain its tested bracket and monotonicity. No extrapolation and no
    declaration of a universal physical limit from sparse resistance bins.
    """
    order=np.argsort(resistance)
    x=np.asarray(resistance,float)[order]; y=np.asarray(fraction,float)[order]
    base=dict(nonmonotonic=bool(np.any(np.diff(y)>1e-12)),r50_ohm=np.nan,
              bracket_low_ohm=np.nan,bracket_high_ohm=np.nan)
    if y[0]<.5:
        return dict(base,status='below_smallest_tested',bracket_high_ohm=x[0])
    if y[0]==.5:
        return dict(base,status='on_tested_bin',r50_ohm=x[0],bracket_low_ohm=x[0],bracket_high_ohm=x[0])
    for i in range(1,len(x)):
        if y[i]==.5:
            return dict(base,status='on_tested_bin',r50_ohm=x[i],bracket_low_ohm=x[i],bracket_high_ohm=x[i])
        if y[i]<.5<=y[i-1]:
            return dict(base,status='interpolated',r50_ohm=x[i-1]+(.5-y[i-1])*(x[i]-x[i-1])/(y[i]-y[i-1]),
                        bracket_low_ohm=x[i-1],bracket_high_ohm=x[i])
    return dict(base,status='above_largest_tested',bracket_low_ohm=x[-1])

def performance(output):
    thermal=pd.read_csv(ROOT/'data/evaluation/scores.csv')
    voltage=pd.read_csv(ROOT/'data/evaluation/voltage_scores.csv')
    rows,health,bias_rows,checks=[],[],[],[]
    for name,data in [('thermal',thermal),('voltage',voltage)]:
        if name=='voltage':
            data=pd.concat([data.assign(scenario=s) for s in ('benign','stress')],ignore_index=True)
        data=data[data.valid]
        for domain in ('all','rest','driving'):
            subset=data if domain=='all' else data[data.domain==domain]
            keys=['window_s','bound_c','scenario','level']
            for key,group in subset[subset.fault=='fisc'].groupby(keys):
                k=int(group.paired_identification.eq(True).sum()); n=len(group)
                lo,hi=interval(k,n)
                rows.append(dict(zip(keys,key),method=name,domain_group=domain,
                    paired_k=k,n=n,fraction=k/n,ci_low=lo,ci_high=hi,
                    alarm_k=int(group.isc_alarm.eq(True).sum())))
            for key,group in subset[subset.fault=='healthy'].groupby(keys[:-1]):
                false=int(group.isc_alarm.eq(True).sum()); n=len(group)
                lo,hi=interval(false,n)
                health.append(dict(zip(keys[:-1],key),method=name,domain_group=domain,
                    false_isc=false,n=n,false_fraction=false/n,false_ci_low=lo,false_ci_high=hi))
            for key,group in subset[subset.fault=='fi'].groupby(keys):
                bias_rows.append(dict(zip(keys,key),method=name,domain_group=domain,
                    false_isc=int(group.isc_alarm.eq(True).sum()),n=len(group)))
    p=pd.DataFrame(rows); p.to_csv(output/'performance.csv',index=False)
    pd.DataFrame(health).to_csv(output/'healthy_false_isc.csv',index=False)
    pd.DataFrame(bias_rows).to_csv(output/'bias_false_isc.csv',index=False)
    # Algebraic check, explicitly not an independent predictive validation.
    for domain in ('all','rest','driving'):
        subset=thermal[thermal.valid & (thermal.fault=='fisc')]
        if domain!='all': subset=subset[subset.domain==domain]
        for key,group in subset.groupby(['window_s','bound_c','scenario']):
            for label,pred in [('same_background',group.background_adjusted_predicted_isc.eq(True)),
                               ('canonical_worst_or_background',group.predicted_isc.eq(True))]:
                actual=group.isc_alarm.eq(True)
                checks.append(dict(zip(['window_s','bound_c','scenario'],key),
                    domain_group=domain,kind=label,comparisons=len(group),
                    physical_windows=len(group[ID].drop_duplicates()),
                    predicted_yes_actual_yes=int((pred&actual).sum()),
                    predicted_yes_actual_no=int((pred&~actual).sum()),
                    predicted_no_actual_yes=int((~pred&actual).sum()),
                    predicted_no_actual_no=int((~pred&~actual).sum()),
                    agreement=float((pred==actual).mean()),
                    interpretation='closed_form_consistency_not_independent_validation'))
    pd.DataFrame(checks).to_csv(output/'closed_form_consistency.csv',index=False)
    boundaries=[]
    for key,group in p.groupby(['method','domain_group','window_s','bound_c','scenario']):
        boundaries.append(dict(zip(['method','domain_group','window_s','bound_c','scenario'],key),
            physical_windows=int(group.n.iloc[0]),**crossing(group.level,group.fraction)))
    empirical=pd.DataFrame(boundaries)
    empirical.to_csv(output/'empirical_r50.csv',index=False)
    predictions=thermal[(thermal.fault=='healthy') & thermal.valid].copy()
    predictions['prior_center_boundary_ohm']=predictions.kappa_c_ohm/(predictions.bound_c+predictions.delta_c)
    predictions['prior_worst_boundary_ohm']=predictions.kappa_c_ohm/(2*predictions.bound_c+predictions.delta_c)
    columns=ID+['temperature_c','domain','bound_c','threshold','kappa_c_ohm',
        'ambient_whitened_norm','delta_c','prior_center_boundary_ohm','prior_worst_boundary_ohm']
    predictions=predictions[columns].drop_duplicates(ID+['bound_c'])
    predictions.to_csv(output/'prior_glr_boundaries.csv',index=False)
    validation=[]
    for row in empirical[empirical.method=='thermal'].to_dict('records'):
        subset=predictions[(predictions.window_s==row['window_s']) & (predictions.bound_c==row['bound_c'])]
        if row['domain_group']!='all': subset=subset[subset.domain==row['domain_group']]
        for background,column in [('center','prior_center_boundary_ohm'),('worst','prior_worst_boundary_ohm')]:
            values=subset[column]
            validation.append(dict(row,background=background,predicted_median_ohm=values.median(),
                predicted_min_ohm=values.min(),predicted_max_ohm=values.max(),
                predicted_windows=len(values),delta_definition='sqrt(calibrated_GLR_c)/norm(sa)',
                uses_matched_healthy_b0=False,
                stress_note='temperature-only additive stress retains original background; not necessarily b0=-Delta'))
    pd.DataFrame(validation).to_csv(output/'prior_vs_empirical_r50.csv',index=False)
    return thermal,voltage,p,pd.DataFrame(health)


def engineering(output):
    prior=pd.read_csv(ROOT/'data/design/prior_kl_boundaries.csv')
    data=pd.read_csv(ROOT/'data/design/engineering_precision_windows.csv')
    data['worst_environment_max_halfwidth_c']=(data.kappa_c_ohm/data.target_resistance_ohm-data.delta_shape_prior_c)/2
    data['feasible_with_known_environment']=data.worst_environment_max_halfwidth_c>=0
    data.loc[~data.feasible_with_known_environment,'worst_environment_max_halfwidth_c']=np.nan
    rows=[]
    for key,group in data.groupby(['window_s','target_resistance_ohm']):
        for domain in ('all','rest','driving'):
            sub=group if domain=='all' else group[group.domain==domain]
            if sub.empty: continue
            yes=sub[sub.feasible_with_known_environment]
            rows.append(dict(zip(['window_s','target_resistance_ohm'],key),domain_group=domain,
                windows=len(sub),feasible_windows=len(yes),
                required_halfwidth_min_c=yes.worst_environment_max_halfwidth_c.min(),
                required_halfwidth_median_c=yes.worst_environment_max_halfwidth_c.median(),
                required_halfwidth_max_c=yes.worst_environment_max_halfwidth_c.max(),
                delta_shape_min_c=sub.delta_shape_prior_c.min(),delta_shape_max_c=sub.delta_shape_prior_c.max()))
    pd.DataFrame(rows).to_csv(output/'engineering_precision_summary.csv',index=False)
    models={t:json.loads((ROOT/f'data/model/{t}C.json').read_text())['parameters'] for t in (0,10,25)}
    table=[]
    for seconds in (1800,3600):
        for temp in (25,10,0):
            delta=prior[(prior.temperature_c==temp)&(prior.window_s==seconds)].delta_shape_prior_c.iloc[0]
            for resistance in (100,150):
                for voltage in (3.4,3.7,4.1):
                    budget=(voltage**2/models[temp]['hA_W_K']/resistance-delta)/2
                    table.append(dict(window_s=seconds,temperature_c=temp,target_ohm=resistance,
                        voltage_v=voltage,delta_shape_c=delta,allowable_halfwidth_c=budget if budget>=0 else np.nan))
    pd.DataFrame(table).to_csv(output/'TableII_constant_voltage_budgets.csv',index=False)
    grid=np.arange(0,1.0001,.005)
    chart=pd.DataFrame({'Ambient_bound_C':grid})
    kappa=3.7**2/models[25]['hA_W_K']
    for seconds,label in [(3600,'60_min_ohm'),(1800,'30_min_ohm'),(600,'10_min_ohm')]:
        delta=prior[(prior.temperature_c==25)&(prior.window_s==seconds)].delta_shape_prior_c.iloc[0]
        chart[label]=kappa/(2*grid+delta)
    chart['Constant_voltage_ceiling_ohm']=np.divide(kappa,2*grid,out=np.full_like(grid,np.nan),where=grid>0)
    chart.to_csv(output/'Fig2_design_chart_origin.csv',index=False)
    return prior


def verify_results(output):
    from pandas.testing import assert_frame_equal
    names=['performance.csv','healthy_false_isc.csv','bias_false_isc.csv','prior_glr_boundaries.csv',
        'prior_vs_empirical_r50.csv','empirical_r50.csv','closed_form_consistency.csv','engineering_precision_summary.csv']
    for name in names:
        got=pd.read_csv(output/name); expected=pd.read_csv(ROOT/'data/reference_results'/name)
        assert_frame_equal(got,expected,check_exact=False,rtol=1e-10,atol=1e-10)
    got=pd.read_csv(output/'Fig2_design_chart_origin.csv')
    expected=pd.read_csv(ROOT/'data/plotting/Fig2_design_chart_origin.csv')
    assert_frame_equal(got,expected,check_exact=False,rtol=1e-9,atol=1e-8)
    return names+['Fig2_design_chart_origin.csv']


def rule_threshold_check(output,thermal,prior):
    threshold=float(norm.isf(1/3600)**2)
    chosen=thermal[thermal.valid & thermal.fault.eq('fisc') & thermal.scenario.eq('stress')].copy()
    lookup=prior[ID+['bound_c','shape_rule_worst_boundary_ohm']]
    chosen=chosen.merge(lookup,on=ID+['bound_c'],validate='many_to_one')
    chosen=chosen[chosen.level<=chosen.shape_rule_worst_boundary_ohm]
    chosen=chosen.sort_values('level').groupby(ID+['bound_c'],sort=False).tail(1)
    chosen['paired_rule_identification']=(chosen.score>threshold)&(chosen.healthy_score<=threshold)
    rows=[]
    for bound,group in chosen.groupby('bound_c'):
        rows.append(dict(bound_c=bound,threshold=threshold,identified=int(group.paired_rule_identification.sum()),windows=len(group)))
    pd.DataFrame(rows).to_csv(output/'rule_threshold_check.csv',index=False)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'outputs/reproduction')
    args=parser.parse_args();output=args.output.resolve()
    if output.exists(): raise SystemExit('Use a new output directory; frozen inputs are never overwritten.')
    output.mkdir(parents=True)
    thermal,voltage,p,h=performance(output)
    prior=engineering(output)
    verified=verify_results(output)
    counts=rule_threshold_check(output,thermal,prior)
    from scripts.paper_outputs import run as paper_outputs
    paper_outputs(output)
    receipt=dict(passed=True,verified_outputs=verified,rule_threshold_check=counts,
        scope='Reaggregation of frozen scores and design inputs; no new raw-data injection or model fitting.')
    (output/'verification.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
