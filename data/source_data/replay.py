"""Replay the structural decomposition with the archived parent structures and pairs."""
from pathlib import Path
import csv
from rdkit import Chem,rdBase

base=Path(__file__).resolve().parent
def read(name):
    with (base/name).open(encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle,delimiter='\t'))

def save(name,fields,rows):
    with (base/name).open('w',encoding='utf-8',newline='') as handle:
        writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(rows)

# Indices 4 and 8 form the shared bond. The nonjunction paths are 0..3 and 5..7.
query=Chem.MolFromSmarts('*1:*:*:*:*2:*:*:*:*:1:2')
reference=Chem.MolFromSmarts('[#6]1:[#7]:[#6]:[#7]:[#6]2:[#6]:[#7H1]:[#7]:[#6]:1:2')
stages=['baseline','fused_5_6','at_least_3_N','C5N4','two_N_each','NN_and_NCN','exact_motif']
labels=['Eligible parents or matched pairs','Aromatic fused five- and six-membered rings','At least three ring nitrogens','Five carbons and four nitrogens','Two nonjunction N atoms in each ring','Adjacent N in the five-membered ring and N-C-N in the six-membered ring','Exact ring orientation and N-H site, using the archived I82 motif assignment']

def depth(molecule,match):
    atoms=[molecule.GetAtomWithIdx(i) for i in match]
    elements=''.join({6:'C',7:'N'}.get(a.GetAtomicNum(),'X') for a in atoms)
    if elements.count('N')<3: return 1
    if elements.count('N')!=4 or elements.count('C')!=5: return 2
    six,five=elements[:4],elements[5:8]
    if six.count('N')!=2 or five.count('N')!=2: return 3
    if 'NN' not in five or 'NCN' not in six: return 4
    if elements=='CNCNCCNNC' and atoms[6].GetTotalNumHs()==1: return 6
    return 5

parents=read('Eligible_SMILES.tsv')
pairs=read('Pair_screen.tsv')
levels={}
for p in parents:
    molecule=Chem.MolFromSmiles(p['parent_smiles'])
    matches=molecule.GetSubstructMatches(query,uniquify=False)
    n=max((depth(molecule,match) for match in matches),default=0)
    assert (n==6)==molecule.HasSubstructMatch(reference)==(p['exact_I82_fused_core']=='True'),p['parent_id']
    levels[p['parent_id']]=n
assert len(levels)==24617 and len(pairs)==4054
paired=[]
for pair in pairs:
    a,b=pair['parent_a'],pair['parent_b']
    level=min(levels[a],levels[b])
    assert (level==6)==bool(pair['retained_pair'])
    paired.append((a,b,level))
expected={frozenset((r['primary_id'],r['control_id'])) for r in read('Pairs.tsv')}
assert {frozenset((a,b)) for a,b,n in paired if n==6}==expected
flags=lambda n:[int(n>=i) for i in range(1,len(stages))]
save('Parent_features.tsv',['parent_id',*stages[1:]],([k,*flags(n)] for k,n in levels.items()))
save('Pair_features.tsv',['parent_a','parent_b',*stages[1:]],([a,b,*flags(n)] for a,b,n in paired))
summary=[]
for i,stage in enumerate(stages):
    np=sum(n>=i for n in levels.values())
    nq=sum(n>=i for a,b,n in paired)
    pp=round(100*np/summary[-1][3],3) if i else ''
    pq=round(100*nq/summary[-1][4],3) if i else ''
    summary.append([i,stage,labels[i],np,nq,pp,pq])
save('Structural_breakdown.tsv',['step','feature','cumulative_criterion','parents','pairs','parent_retention_pct','pair_retention_pct'],summary)
print(rdBase.rdkitVersion,[r[3:] for r in summary])

