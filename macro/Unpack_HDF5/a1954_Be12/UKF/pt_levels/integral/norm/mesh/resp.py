"""linear mesh response learned from recorded traces: mesh(t) = sum_k h_k q(t - k), q = hit charge per 8 TB (as in the simulation). fit on odd runs, tested on even runs and vice versa"""
import numpy as np,glob,os
off={142:10,212:6}; A=np.load('mtr.npy'); H,T=A[:,:5],A[:,5:]; pr={}
for f in glob.glob('out/d*.ok'):
    r=int(os.path.basename(f)[1:-3]); a=np.loadtxt(f[:-3]+'.txt',ndmin=2)
    for q in a: pr[(r,int(q[0]))]=q[3:]/1e6
k=np.array([(int(h[0]),int(h[1])+off.get(int(h[0]),0)) in pr for h in H]); H,T=H[k],T[k]; q=np.array([pr[(int(h[0]),int(h[1])+off.get(int(h[0]),0))] for h in H]); m=T[:,1150:].max(1); ok=m<1650
def mesh(rt,t0): # resample mesh to 8-TB bins
    s=t0+rt*8*(np.arange(-3,64)+.5); n=int(rt*4); g=[T[:,max(int(c)-n,0):int(c)+n+1].mean(1) for c in s if c+n<2040]; return np.array(g).T
def design(q,nb,K=30,pre=2):
    Q=np.pad(q,((0,0),(0,40))); X=np.zeros((len(q),nb,K))
    for j in range(nb):
        for a in range(K):
            i=j-3-a+pre
            if 0<=i<64: X[:,j,a]=Q[:,i]
    return X
def fitk(X,Y,lam=3e-2):
    x=X.reshape(-1,X.shape[2]); y=Y.reshape(-1); K=x.shape[1]; R=np.diff(np.eye(K),2,axis=0); S=x.T@x; return np.linalg.solve(S+lam*np.trace(S)/K*(R.T@R),x.T@y)
if __name__=='__main__':
    odd=H[:,0]%2==1; best=(9e9,)
    for rt in np.arange(3,8.1,.5):
        for t0 in (1020,1060,1100):
            Y=mesh(rt,t0); X=design(q,Y.shape[1]); h=fitk(X[odd&ok],Y[odd&ok]); e=np.sqrt(np.mean((X[~odd&ok]@h-Y[~odd&ok])**2)); best=min(best,(e,rt,t0))
    print('best rms %.0f ADC, samples/TB %.1f, t0 %d; rms of the mesh itself %.0f'%(*best,np.sqrt(np.mean(mesh(best[1],best[2])[~odd&ok]**2)))); _,rt,t0=best; Y=mesh(rt,t0); X=design(q,Y.shape[1]); p=np.zeros(len(q))
    for a in (odd,~odd): p[~a]=(X[~a]@fitk(X[a&ok],Y[a&ok])).max(1)
    print('response (per 8 TB)',(fitk(X[ok],Y[ok])).round(0).tolist()); ds=H[:,2]<10; f=H[:,2]==3; be=(H[:,3]>500)&(H[:,3]<800)
    from scipy.stats import spearmanr
    for l,z in (('ds all beams',ds&ok),('ds 12Be',ds&ok&be),('recorded 12Be tritons',(H[:,2]==11)&be&ok)): u=z&(m>150); r=np.log(p[u].clip(5)/m[u]); print(l,'n',u.sum(),'rho %.2f'%spearmanr(p[u],m[u])[0],'pred/meas median %.2f, 68%% log width %.2f'%(np.exp(np.median(r)),np.subtract(*np.percentile(r,[84,16]))/2))
    for l,z in (('all beams',ds),('12Be',ds&be)): print('turn-on vs predicted',l,' '.join(f'{u}-{v}:{f[z&(p>=u)&(p<v)].sum()}/{(z&(p>=u)&(p<v)).sum()}' for u,v in zip((0,100,200,300,400,500,600,700,900),(100,200,300,400,500,600,700,900,9999))))
    for r,i in ((156,1389),(156,8173),(200,2417),(218,29048),(165,3849),(146,2115)): j=np.where((H[:,0]==r)&(H[:,1]==i))[0][0]; print('  event',r,i,'measured %.0f predicted %.0f'%(m[j],p[j]))
    np.savez('resp.npz',rt=rt,t0=t0,h=fitk(X[ok],Y[ok]),nb=Y.shape[1],p=p,m=m,H=H)
