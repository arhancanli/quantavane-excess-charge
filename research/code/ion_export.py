# Round an LP solution to an exact decimal certificate and lower beta by a margin.
import pickle,json,sys
r=pickle.load(open(sys.argv[1],'rb')); m=float(sys.argv[2]); T=[(l,f"{k:.6f}",f"{sg:g}",f"{v:.7f}") for l,k,sg,v in r['terms'] if v>1e-6]
b=f"{r['beta_safe']-m:.5f}"; json.dump(dict(s=f"{r['s']:g}",beta=b,U="7.0",terms=T),open(sys.argv[3],'w'),indent=0); print("s",r['s'],"beta",b,"const",1/float(b),"terms",len(T),"H0",sum(float(t[3]) for t in T))
