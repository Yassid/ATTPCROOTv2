"""7.5 MeV window (7.2-8.1) versus theta_cm: new GENFIT, old GENFIT, Spyral (no railed vertex); sidebands; vertex halves of the 53-75 deg part"""
import numpy as np,sys,re
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana')
U=931.494; mb,mp,mt=12.0247267*U,1.0072765*U,3.0155007*U; ED=np.array([12,20,26,32,39,46,53,61,75.])
def tc(th,ke,eb=155.):
    pb=np.sqrt(eb**2+2*eb*mb); bt=pb/(eb+mb+mp); g=1/np.sqrt(1-bt*bt); p=np.sqrt(ke**2+2*ke*mt); c=np.cos(np.radians(th)); return 180-np.degrees(np.arctan2(p*np.sin(np.radians(th)),g*(p*c-bt*(ke+mt))))
A='/home/yassid/a1954_Be12_reco_'; F={'new GENFIT':A+'fb/ana/csv/data_fb.csv','old GENFIT':A+'int/ana/csv/data_v2sim.csv','Spyral':A+'int/ana/csv/data_spyok.csv'}
acc={}
for e in (7371,7542):
    d=np.loadtxt(f'{A}fb/ana/csv/sim_{e:05d}_emb.csv',delimiter=',',skiprows=2); k=(d[:,1]>10)&(d[:,1]<42)&(d[:,2]>10)&(d[:,2]<30); acc[e]=np.histogram(tc(d[k,1],d[k,2]),ED)[0]
sr=2*np.pi*(np.cos(np.radians(ED[:-1]))-np.cos(np.radians(ED[1:]))); print('bins',ED); print('accepted sim 7.4+7.5',acc[7371]+acc[7542])
for n,f in F.items():
    d=np.loadtxt(f,delimiter=',',skiprows=1); k=(d[:,1]>10)&(d[:,1]<42)&(d[:,2]>10)&(d[:,2]<30); d=d[k]; t=tc(d[:,1],d[:,2])
    H=lambda l,h:np.histogram(t[(d[:,0]>l)&(d[:,0]<h)],ED)[0]
    w,s6,sb=H(7.2,8.1),H(5.5,6.9),H(8.3,9.2); print(f'{n:11s} 7.5 window',w,'| ~6',s6,'| 8.3-9.2',sb,f'| 7.5/6 ratio 26-53: {w[2:6].sum()/s6[2:6].sum():.2f}  53-75: {w[6:].sum()/s6[6:].sum():.2f}')
m=np.loadtxt('/home/yassid/spyral_be12/embed/match.txt'); t=tc(m[:,3],m[:,4]); z=m[:,5]-116.1
for l,s in (('7.5, 53-75 deg',(m[:,2]>7.2)&(m[:,2]<8.1)&(t>53)&(t<75)),('~6, 53-75 deg',(m[:,2]>5.5)&(m[:,2]<6.9)&(t>53)&(t<75)),('7.5, 20-53 deg',(m[:,2]>7.2)&(m[:,2]<8.1)&(t<53))):
    print(f'{l:16s} n {s.sum():3d} vz bins 0-200-400-600-800',np.histogram(z[s],[0,200,400,600,1000])[0],'median KE %.1f'%np.median(m[s,4]),'Spyral agree %d of %d'%((m[s,7]<=1).sum(),s.sum()),'runs 142-159/162-176/195-224',np.histogram(m[s,0],[140,161,180,230])[0])
