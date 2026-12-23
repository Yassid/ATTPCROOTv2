import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('sug2.py').read().split("# valley")[0])
exec("V=json"+open('sug2.py').read().split("V=json")[1].split("strip=")[0])
O='/home/yassid/a1954_Be12_reco_s1/'; J=json.load(open(O+'triton_12Be_int_v2.json')); c=D[:,1]; m0=Path(V).contains_points(D[:,:2]); f=open('sug_gates.txt','w')
for n,k in (('suggested',.90),('loose',.86)):
    vv=make(k); J['name']=f'triton_12Be_int_v3_{n}'; J['vertices']=vv; json.dump(J,open(O+J['name']+'.json','w')); m=Path(vv).contains_points(D[:,:2]); print(n,'tracks',m.sum(),'v2',m0.sum(),'gained',(m&~m0).sum(),'lost',(m0&~m).sum())
np.savetxt('sug_pts.txt',D[:,:2],fmt='%.4f')
for i,vv in enumerate((V,make(.90),make(.86))): np.savetxt(f'sug_g{i}.txt',np.array(vv+[vv[0]]),fmt='%.4f')
b_=np.arange(.4,2.001,.02); np.savetxt('sug_line.txt',np.c_[y(b_)*.8923,b_],fmt='%.4f')
