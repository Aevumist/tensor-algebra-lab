#!/usr/bin/env python3
"""Validate the aggregate-only report and compute static opportunities, not timing predictions."""
import json
import re
import sys
from pathlib import Path

REV='d991994cb289fa335270f2b8f214132ddc1bc5f8'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def summarize(records):
    require(len(records)>0 and len(records)%3==0, 'incomplete stage reports')
    results=[]
    seen=set()
    for i in range(0,len(records),3):
        p,*alus=records[i:i+3]
        stage=p['stage']
        require(stage not in seen, 'duplicate stage'); seen.add(stage)
        require(p['schema']=='ziren-public-program-v1' and p['upstream']==REV, 'wrong program schema/revision')
        require(re.fullmatch('[0-9a-f]{64}',p['program_setup_digest']) is not None,'invalid setup digest')
        chips={c['chip']:c for c in p['chips']}
        require(len(chips)==len(p['chips']), 'duplicate chip')
        area=sum(c['committed_rows']*(c['main_width']+c['prep_width']) for c in chips.values())
        require(area>0 and all(0<=c['organic_rows']<=c['committed_rows'] for c in chips.values()),'bad chip heights')
        result={'stage':stage,'public_program_setup_digest':p['program_setup_digest'],'input':p['input'],
                'instruction_count':p['instruction_count'],'total_static_trace_cells':area,'alu':[]}
        require({a['chip'] for a in alus}=={'BaseAlu','ExtAlu'},'missing ALU chip')
        for a in alus:
            require(a['schema']=='ziren-public-alu-structure-v1' and a['stage']==stage,'wrong ALU schema/stage')
            c=chips[a['chip']]; n=a['committed_rows']; b=a['blocks16']; r=a['prep_rank']
            require(all(a[k]==c[k] for k in ('committed_rows','main_width','prep_width')),'chip dimensions mismatch')
            require(b==(n+15)//16 and c['organic_rows']==(a['instructions']+3)//4,'row/block mismatch')
            require(0<=a['selector_rank']<=min(20,r) and 0<=r<=min(n,40),'invalid rank')
            require(sum(a['opcode_counts_add_sub_mul_div'])==a['instructions'],'opcode mismatch')
            for k in ('address_candidate','conservative_address_candidate'):
                s=a[k]; l=s['linear_dimension_hist']; alias=s['alias_dimension_hist']; period=s['representative_period_hist_1_2_4_8_16']
                require(len(l)==len(alias)==13 and len(period)==5 and sum(l)==sum(alias)==b and min(l+alias+period)>=0,'bad basis histogram')
                require(sum(j*x for j,x in enumerate(l))<=sum(j*x for j,x in enumerate(alias))==sum(period),'bad rank/period counts')
                require(0<=s['first_join_rank_growth_pairs']<=b//2,'bad join count')
            require(set(a['selector_patterns'])=={'real','add','sub','mul','div'},'bad selector set')
            for s in a['selector_patterns'].values():
                require(s['zero']+s['constant_nonzero']+s['variable']==4*b and 0<=s['unique_variable']<=s['variable'],'bad selector counts')
            h=a['conservative_address_candidate']['linear_dimension_hist']
            result['alu'].append({'chip':a['chip'],'rows':n,'prep_rank_of_40':r,'selector_rank':a['selector_rank'],
                'prep_coordinate_reduction_fraction':(40-r)/40,'mean_candidate_main_vector_dimension_of_12':sum(j*x for j,x in enumerate(h))/b if b else 0,
                'static_trace_cell_fraction':n*(a['main_width']+a['prep_width'])/area,
                'variable_mul_div_slot_fraction':sum(a['selector_patterns'][k]['variable'] for k in ('mul','div'))/(8*b) if b else 0,
                'first_join_rank_growth_pairs':a['conservative_address_candidate']['first_join_rank_growth_pairs']})
        results.append(result)
    return {'schema':'ziren-public-structure-summary-v1','upstream':REV,
            'scope':'compiled public shape representatives; static cell fractions and candidate dimensions, not measured proof time or valid-witness certificates',
            'stages':results}


if __name__=='__main__':
    records=[json.loads(l) for l in Path(sys.argv[1]).read_text().splitlines() if l.strip()]
    print(json.dumps(summarize(records),indent=2,sort_keys=True))
