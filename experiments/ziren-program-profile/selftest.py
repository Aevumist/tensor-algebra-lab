#!/usr/bin/env python3
"""Independent exact oracle for the public ALU profiler's input and aggregates.
Fixtures only validate the analyzer; none claims to be a compiled recursion program.
"""
import json
import random
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

P = 2130706433


def rank(rows, width):
    """Independent modular row elimination: pivot by column over a full matrix."""
    rows = [list(r) for r in rows if any(r)]
    k = 0
    for col in range(width):
        pivot = next((i for i in range(k, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        inv = pow(rows[k][col], -1, P)
        rows[k] = [(x * inv) % P for x in rows[k]]
        for i in range(k + 1, len(rows)):
            if rows[i][col]:
                a = rows[i][col]
                rows[i] = [(x - a * y) % P for x, y in zip(rows[i], rows[k])]
        k += 1
        if k == len(rows):
            break
    return k


def gates(slot):
    return [sum(slot[3:7]), slot[3], slot[4], slot[5], slot[7] + slot[8]]


def slot(out, a, b, opcode, mult, asserted=False):
    flags = [int(opcode == k) for k in range(4)]
    return [out, a, b, *flags, int(opcode == 3 and mult != 0), int(asserted), mult]


def layout(seed, inner, instructions, rows, kind):
    rng = random.Random(seed)
    data = []
    for i in range(rows):
        row = []
        for s in range(4):
            if 4 * i + s >= instructions:
                row += [0] * 10
                continue
            if kind == 0:
                values = slot(6 * i + s + 2, 6 * i, 6 * i + 1, s, 1)
            elif kind == 1:
                op = (s + i // 16) % 4
                # Alternate public alias partitions and nonzero/dead division gates.
                a = 3 * (i % 4) + (s // 2 if i // 16 % 2 else 0)
                b = a + 1
                values = slot((i * 13 + s + 2) % 127, a, b, op, (i+s) % 3, op == 3 and i % 2 == 0)
            elif kind == 2:
                op = rng.randrange(4)
                values = slot(*(rng.randrange(P) for _ in range(3)), op, rng.randrange(3), op == 3 and bool(rng.randrange(2)))
            else:
                # A real address 0 must not alias a padded slot. A dead output
                # must not be merged by the conservative candidate.
                op = (s + i) % 4
                values = slot(0, 0, i % 2, op, 0, op == 3 and s % 2 == 0)
            row += values
        data.append(row)
    return inner, instructions, data


def encode(inner, instructions, rows):
    return struct.pack('<8sIIQQ', b'ZPREP001', inner, 40, len(rows), instructions) + b''.join(struct.pack('<40I', *row) for row in rows)


def analyze(inner, instr, rows):
    blocks = [rows[i:i+16] + [[0] * 40] * max(0, i+16-len(rows)) for i in range(0, len(rows), 16)]
    prep_rank = rank(rows, 40)
    selector_rank = rank([sum((gates(r[10*s:10*s+10]) for s in range(4)), []) for r in rows], 20)
    all_slots = [r[s:s+10] for r in rows for s in range(0, 40, 10) if sum(r[s+3:s+7])]
    ops = [sum(s[3+i] for s in all_slots) for i in range(4)]
    patterns = {}
    for g, name in enumerate(['real', 'add', 'sub', 'mul', 'div']):
        vectors = [tuple(gates(row[10*s:10*s+10])[g] for row in b) for b in blocks for s in range(4)]
        var = [v for v in vectors if len(set(v)) > 1]
        patterns[name] = {'zero':sum(not any(v) for v in vectors), 'constant_nonzero':sum(len(set(v))==1 and v[0]!=0 for v in vectors),
                          'variable':len(var), 'unique_variable':len(set(var))}

    def structure(conservative):
        aliases, linear, periods = [0]*13, [0]*13, [0]*5
        rels = []
        for block in blocks:
            sig = []
            for c in range(12):
                v = []
                for j, row in enumerate(block):
                    s = row[10*(c//3):10*(c//3+1)]
                    v.append(None if not sum(s[3:7]) else ('dead', j, c) if conservative and c%3==0 and s[9]==0 else ('addr', s[c%3]))
                sig.append(tuple(v))
            eq = []
            reps = {}
            for c, v in enumerate(sig):
                if all(x is None for x in v):
                    e = [0]*12; e[c]=1; eq.append(e)
                elif v in reps:
                    e = [0]*12; e[c]=1; e[reps[v]]=P-1; eq.append(e)
                else:
                    reps[v] = c
                    m = next(m for m in (1,2,4,8,16) if v==v[:m]*(16//m)); periods[m.bit_length()-1]+=1
            aliases[12-rank(eq,12)] += 1
            for s in range(4):
                slots = [r[10*s:10*s+10] for r in block if sum(r[10*s+3:10*s+7])]
                if slots and (all(x[3] for x in slots) or all(x[4] for x in slots)):
                    e = [0]*12; e[3*s]=1; e[3*s+1]=P-1; e[3*s+2]=P-1 if slots[0][3] else 1; eq.append(e)
            n = rank(eq,12); linear[12-n] += 1; rels.append((eq,n))
        grow = 0
        for i in range(0,len(rels)-1,2):
            (a,ra),(b,rb)=rels[i:i+2]
            joined=12-ra-rb+rank(a+b,12)
            assert joined>=max(12-ra,12-rb)
            grow += joined>max(12-ra,12-rb)
        return {'alias_dimension_hist':aliases,'linear_dimension_hist':linear,'representative_period_hist_1_2_4_8_16':periods,'first_join_rank_growth_pairs':grow}

    return {'schema':'ziren-public-alu-structure-v1','stage':'selftest','chip':'BaseAlu' if inner==1 else 'ExtAlu','committed_rows':len(rows),
            'instructions':instr,'blocks16':len(blocks),'main_width':12*inner,'prep_width':40,'prep_rank':prep_rank,'selector_rank':selector_rank,
            'opcode_counts_add_sub_mul_div':ops,'division_assertions':sum(x[8] for x in all_slots),
            'dead_divisions':sum(x[6] and x[7]+x[8]==0 for x in all_slots),'zero_multiplicity_outputs':sum(x[9]==0 for x in all_slots),
            'address_candidate':structure(False),'conservative_address_candidate':structure(True),'selector_patterns':patterns}


def main():
    binary = str(Path(sys.argv[1]).resolve())
    cases = [layout(0,5,4000,1024,0), layout(0,1,4000,1024,0)]
    for n in (0,1,4,5,63,64,65,129,255,257,511,1025):
        for kind in range(4):
            rows = max(16, ((n+127)//128)*32) if n%2 else (n+3)//4
            cases.append(layout(n+kind, 1 if kind%2 else 5, n, rows, kind))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'data.bin'
        for case in cases:
            raw = encode(*case); path.write_bytes(raw)
            actual = json.loads(subprocess.check_output([binary,str(path),'selftest'],text=True))
            expected = analyze(*case)
            assert actual==expected, (case[:2],len(case[2]),actual,expected)
        inner, n, rows = layout(0,5,64,32,0)
        good=encode(inner,n,rows)
        invalid = [b'',good[:10],good[:-1],good+b'\0',b'X'+good[1:],good[:8]+struct.pack('<I',3)+good[12:],good[:12]+struct.pack('<I',39)+good[16:],good[:24]+struct.pack('<Q',129)+good[32:]]
        for index, value in [(0,P),(3,2),(4,1),(7,1),(16*40,1)]:
            b=bytearray(good);struct.pack_into('<I',b,32+index*4,value);invalid.append(bytes(b))
        for data in invalid:
            path.write_bytes(data)
            run=subprocess.run([binary,str(path),'selftest'],capture_output=True,text=True)
            assert run.returncode==1 and run.stderr.startswith('profile:') and not run.stdout, (run.returncode,run.stdout,run.stderr)
    sample=analyze(*cases[0]);assert sample['prep_rank']==2 and sample['selector_rank']==1
    assert sample['address_candidate']['alias_dimension_hist'][6]==63 and sample['address_candidate']['linear_dimension_hist'][4]==63
    summary_cases=check_summary()
    print(json.dumps({'summary_validation_cases':summary_cases,'schema':'ziren-public-alu-analyzer-selftest-v1','valid_cases':len(cases),'invalid_cases':len(invalid),
                      'public_four_ops_reconstructed_layout':sample},sort_keys=True))


def check_summary():
    from copy import deepcopy
    from summarize import summarize, REV
    alus=[]
    for inner in (1,5):
        a=analyze(*layout(0,inner,4000,1024,0)); a['stage']='normalize-min'; alus.append(a)
    p={'schema':'ziren-public-program-v1','upstream':REV,'stage':'normalize-min',
       'input':{'test_only':True},'program_setup_digest':'0'*64,'instruction_count':8000,
       'chips':[{'chip':a['chip'],'organic_rows':1000,'committed_rows':1024,
                 'main_width':a['main_width'],'prep_width':40} for a in alus]}
    records=[p,*alus]; assert len(summarize(records)['stages'])==1
    bad=[records[:2],records+records]
    for index,key,value in [(0,'upstream','wrong'),(1,'selector_rank',41),(1,'committed_rows',1023)]:
        t=deepcopy(records);t[index][key]=value;bad.append(t)
    t=deepcopy(records);t[2]['selector_patterns']['mul']['variable']+=1;bad.append(t)
    t=deepcopy(records);t[2]['address_candidate']['linear_dimension_hist'][4]+=1;bad.append(t)
    for t in bad:
        try: summarize(t)
        except ValueError: pass
        else: raise AssertionError('accepted malformed aggregate')
    return {'valid':1,'invalid':len(bad)}


if __name__=='__main__':
    main()
