from pathlib import Path
import csv,statistics as st
root=Path(__file__).resolve().parent

def read(name):
    with (root/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def write(name,rows):
    with (root/name).open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

series={}
contacts=[]
for family,sites in [('DF1',[411,465,470,401]),('DF2',[432,486,491,422]),('DF3',[438,492,497,428])]:
    rows=read(f'{family}_Ind-Ac_metrics.csv')
    assert len(rows)==10001
    columns=[f'residue_{i}_min_A' for i in sites]
    concurrent=sum(all(float(x[k])<=4.5 for k in columns) for x in rows)
    contacts.append(dict(family=family,Trp_sites='/'.join(str(s) for s in sites[:3]),Asp_site=sites[3],contact_limit_A=4.5,frames=len(rows),simultaneous_frames=concurrent,percent=100*concurrent/len(rows)))
    series[family+'_Ind-Ac']=[(float(x['time_ns']),float(x['ligand_RMSD_A']),int(x['contacts_4p5A'])) for x in rows]
for x in read('paired_and_family_metrics.csv'):
    ligand={'RA05641':'THIQ-Me','RA19149':'THIQ-H','RA16320':'Ind-Me'}[x['system'].split('__')[1]]
    series.setdefault(x['system'][:3]+'_'+ligand,[]).append((float(x['time_ns']),float(x['rmsd_A']),int(x['contacts'])))
summary=[]
for name,points in series.items():
    assert len(points)==10001
    for start in range(0,100,20):
        data=[x for x in points if start<=x[0]<start+20 or (start==80 and x[0]==100)]
        summary.append(dict(system=name,start_ns=start,end_ns=start+20,frames=len(data),median_rmsd_A=st.median(x[1] for x in data),median_contacts=st.median(x[2] for x in data)))
write('four_site_contacts.tsv',contacts)
write('intervals_20ns.tsv',summary)
print(contacts)

