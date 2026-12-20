"""Optional Monte Carlo calibration from frozen healthy projection matrices.

The calibration algorithm is copied from the research implementation; input
paths alone are adapted. This does not rebuild projections from raw MAT data.
"""
import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import norm, binom
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.diagnoser import thermal_glr_projections
from src.design_baseline import voltage_glr_projections
INPUT=ROOT/'data/calibration'
KEY=['temperature_c','domain','window_s','bound_c']

def calibrate(output, meta, arrays, exponent=18):
    """Gaussian upper tolerance quantiles at +Delta; zero/fitted bias for V.

    The positive endpoint is the requested temperature least-favourable null.
    For voltage, include both the existing healthy fitted current offset and
    zero offset: do not make weak-null protection depend on a large fitted bias.
    A binomial upper order statistic protects the true 99% quantile against
    finite simulation error, with familywise failure probability at most .001
    over <=3*len(meta)*3 null configurations. The one-sided analytic floor is
    retained as extra protection. No evaluation outcome enters this rule.
    Separate independent MC checks evaluate the entire ambient grid afterwards.
    """
    details, summaries = [], []
    analytic_floor = float(norm.isf(.01)**2)
    count=2**exponent
    family_configurations=3*len(meta)*3
    failure_per_configuration=.001/family_configurations
    order=int(binom.ppf(1-failure_per_configuration,count,.99))
    if order>=count:
        raise ValueError('Not enough simulations for the tolerance bound')
    for name in ('thermal','voltage'):
        old = pd.read_csv((INPUT/'configuration_thermal.csv') if name == 'thermal'
                          else (INPUT/'configuration_voltage.csv'))
        dimension = 2 if name == 'thermal' else 3
        z = np.random.default_rng(20261210+dimension).standard_normal((count,dimension))
        for item in old.to_dict('records'):
            bound = item['bound_c']
            chosen = meta[(meta.temperature_c == item['temperature_c'])
                & (meta.domain == item['domain']) & (meta.window_s == item['window_s'])]
            group_details = []
            for index, row in chosen.iterrows():
                gram = arrays[f'{name}_gram_{index}']
                fit = arrays[f'{name}_fit_{index}_{bound}']
                vals,vecs = np.linalg.eigh(gram)
                root = vecs*np.sqrt(np.maximum(vals,0.))
                noise = z@root.T
                means = [0.] if name == 'thermal' else list(dict.fromkeys([float(fit[1]),0.]))
                quantiles, raw_quantiles = [], []
                for bias in means:
                    samples = noise+bound*gram[0]
                    if name == 'voltage':
                        samples = samples+bias*gram[1]
                    values = (thermal_glr_projections(samples,gram,bound) if name == 'thermal'
                              else voltage_glr_projections(samples,(gram,bound)))
                    raw_quantiles.append(float(np.quantile(values,.99,method='higher')))
                    quantiles.append(float(np.partition(values,order)[order]))
                detail = dict(row, method=name,bound_c=bound,score=float(fit[0]),
                    fitted_offset_c=float(fit[1] if name == 'thermal' else fit[2]),
                    fitted_bias_a=np.nan if name == 'thermal' else float(fit[1]),
                    gaussian_center_c=bound,gaussian_q99=max(quantiles),
                    gaussian_raw_q99=max(raw_quantiles),
                    endpoint_fitted_bias_q99=quantiles[0],
                    endpoint_zero_bias_q99=quantiles[-1],calibration_samples=len(z),
                    upper_order_index_zero_based=order,
                    family_failure_probability=.001,family_configurations=family_configurations)
                group_details.append(detail)
            if group_details:
                empirical = float(np.quantile([r['score'] for r in group_details],.99,method='higher'))
                gaussian = max(r['gaussian_q99'] for r in group_details)
                threshold = max(empirical,gaussian,analytic_floor)
            else:
                empirical = gaussian = threshold = np.nan
            summaries.append({**{k:item[k] for k in KEY},'method':name,
                'old_threshold':item['threshold'],'threshold':threshold,
                'empirical_q99':empirical,'gaussian_endpoint_q99':gaussian,
                'one_sided_floor':analytic_floor,'healthy_windows':len(group_details),
                'calibrated':len(group_details)>0})
            for detail in group_details:
                details.append(dict(detail,threshold=threshold))
            print(f'Endpoint null: {name} {item["temperature_c"]}C {item["domain"]} {item["window_s"]}s {bound}: {threshold:.6g}',flush=True)
    pd.DataFrame(details).to_csv(output/'calibration_windows.csv',index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(output/'calibration_summary.csv',index=False)
    return summary

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'outputs/recalibration')
    args=parser.parse_args()
    if args.output.exists(): raise SystemExit('Use a new output directory.')
    args.output.mkdir(parents=True)
    meta=pd.read_csv(INPUT/'healthy_template_manifest.csv')
    with np.load(INPUT/'healthy_template_projections.npz') as data:
        calibrate(args.output,meta,dict(data),18)
    print('Saved calibration; no injections or raw-data projections regenerated.')
