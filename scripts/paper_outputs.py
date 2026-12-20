"""Rebuild Figure 3 data and structural Table I directly from public inputs."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.structural_variants import build_variant


def run(output):
    p=pd.read_csv(output/'performance.csv')
    for seconds in (600,1800,3600):
        data=p[(p.bound_c==.35)&(p.domain_group=='all')&(p.window_s==seconds)]
        rows=[]
        for level in sorted(data.level.unique()):
            for method,scenario,label in [('thermal','benign','Temperature_original'),('thermal','stress','Temperature_stress'),('voltage','benign','Voltage_only')]:
                row=data[(data.level==level)&data.method.eq(method)&data.scenario.eq(scenario)].iloc[0]
                rows.append(dict(Resistance_ohm=level,Series=label,k=int(row.paired_k),n=int(row.n),Percent=100*row.fraction,
                    Lower95_pct=100*row.ci_low,Upper95_pct=100*row.ci_high,
                    Minus_error_pct=100*(row.fraction-row.ci_low),Plus_error_pct=100*(row.ci_high-row.fraction)))
        frame=pd.DataFrame(rows);name=f'Fig3_{seconds//60}min_counts_and_CI.csv'
        frame.to_csv(output/name,index=False)
        assert_frame_equal(frame,pd.read_csv(ROOT/'data/plotting'/name),check_exact=False,rtol=1e-10,atol=1e-10)
    data=pd.read_csv(output/'prior_vs_empirical_r50.csv')
    data=data[(data.bound_c==.35)&data.domain_group.eq('all')]
    rows=[]
    for seconds in (600,1800,3600):
        subset=data[data.window_s==seconds]
        def pick(scenario,background,col):
            return float(subset[subset.scenario.eq(scenario)&subset.background.eq(background)].iloc[0][col])
        rows.append(dict(Window_min=seconds//60,Prior_center_median_ohm=pick('benign','center','predicted_median_ohm'),
            Prior_worst_median_ohm=pick('benign','worst','predicted_median_ohm'),
            Empirical_original_R50_ohm=pick('benign','center','r50_ohm'),Empirical_stress_R50_ohm=pick('stress','center','r50_ohm')))
    frame=pd.DataFrame(rows);frame.to_csv(output/'Fig3_boundary_plot.csv',index=False)
    assert_frame_equal(frame,pd.read_csv(ROOT/'data/plotting/Fig3_boundary_plot.csv'),check_exact=False,rtol=1e-10,atol=1e-10)
    summaries=[];selected=[]
    for mode in ('nonthermal','temperature_measurement_only','known_ambient','unknown_ambient_signal','unknown_ambient_constant'):
        model=build_variant(mode);msos=model.MSO();fsm=np.asarray(model.FSM(msos),int)
        i,j=model.f.index('f_i'),model.f.index('f_isc')
        mixed=np.asarray(model.IsolabilityAnalysis(causality='mixed',permute=False))
        integral=np.asarray(model.IsolabilityAnalysis(causality='int',permute=False))
        summaries.append(dict(mode=mode,equations=len(model.X),unknowns=len(model.x),mso_count=len(msos),
            target_pair_isolable_mixed=not bool(mixed[i,j] or mixed[j,i]),
            target_pair_isolable_integral=not bool(integral[i,j] or integral[j,i])))
        if mode=='nonthermal': selected.append(dict(Model='Electrical',MSO='Unique MSO',f_i=int(fsm[0,i]),g=int(fsm[0,j])))
        if mode=='known_ambient':
            for signature,label in [((0,1),'MSO1'),((1,0),'MSO2')]:
                hits=[k for k,row in enumerate(fsm) if (row[i],row[j])==signature]
                if not hits: raise AssertionError('Expected selected MSO signature missing')
                k=hits[0];selected.append(dict(Model='Electro-thermal',MSO=label,f_i=int(fsm[k,i]),g=int(fsm[k,j])))
            pd.DataFrame(fsm,columns=model.f).to_csv(output/'all_electrothermal_MSO_signatures.csv',index=False)
    pd.DataFrame(summaries).to_csv(output/'structural_conditions.csv',index=False)
    pd.DataFrame(selected).to_csv(output/'TableI_selected_MSO_signatures.csv',index=False)
    print('Verified Figure 3 counts, intervals and boundary data; rebuilt structural conditions and Table I.')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--output',type=Path,default=ROOT/'outputs/reproduction')
    run(a.parse_args().output)
