import os,json,urllib.request as u
E=252645135;M=E*17;F0=16843009;F7=F0<<7;J1=F0*17;J6=J1<<3
N=[chr(97+2*(i&3)+(i>>2&1))+str((i>>2)+1)for i in range(32)]
A=[6,2,4,8,14,22,34,0];C=[0,0,3,6,6,3,0,0];D=[0,1,3,4,4,3,1,0];G=[0,2,4,6,6,4,2,0]
def t(a,b):return[a[i>>2]+b[2*(i&3)+(i>>2&1)]for i in range(32)]
PM=t(A,C);WM=t(A[::-1],C);PK=t(D,G)
T={};K=[0]*64;Z=[0]
class Q(Exception):...
def ne(x):return((x&E)<<4|(x&M-E&~F7)<<5)&M
def nw(x):return((x&E&~F0)<<3|(x&M-E)<<4)&M
def se(x):return(x&E)>>4|(x&M-E&~F7)>>3
def sw(x):return(x&E&~F0)>>5|(x&M-E)>>4
SF=(ne,nw,se,sw);SO=(-5,-4,3,4)
def ap(st,s,p,c):
 L=list(st);a=p[0];z=p[-1];o=2*s;e=2-2*s;k=(L[o+1]>>a)&1
 for q in c:
  b=1<<q;L[e]&=~b;L[e+1]&=~b
 L[o]&=~(1<<a);L[o+1]&=~(1<<a)
 L[o+1 if k or(s==0 and z>27)or(s==1 and z<4)else o]|=1<<z
 return tuple(L)
def jx(st,s,pos,kg,pa,ca,sc,li,mi,ek,lm):
 w=sc+(175 if(ek>>mi)&1 else 100)
 if not kg and(lm>>li)&1:return[(pa+(li,),ca+(mi,),w)]
 return ex(ap(st,s,(pos,li),(mi,)),s,li,kg,pa+(li,),ca+(mi,),w)
def ex(st,s,pos,kg,pa,ca,sc):
 o=2*s;em,ek=st[2-o],st[3-o];fd=(2*s,2*s+1);lm=(0xF0000000,15)[s]
 en=em|ek;e=~(st[0]|st[1]|st[2]|st[3])&M;p=1<<pos;ds=(0,1,2,3)if kg else fd;out=[]
 for d in ds:
  m=SF[d](p)&en
  if m:
   mi=m.bit_length()-1;l=SF[d](m)&e
   if l:out+=jx(st,s,pos,kg,pa,ca,sc,l.bit_length()-1,mi,ek,lm)
 return out or[(pa,ca,sc)]
def jm(bb,d,st,s,kg,en,ek,e,lm):
 out=[];l=SF[d](SF[d](bb)&en)&e
 while l:
  b=l&-l;i=b.bit_length()-1;l-=b;m=i+SO[d]+((i>>2)&1);q=m+SO[d]+((m>>2)&1)
  out+=jx(st,s,q,kg,(q,),(),0,i,m,ek,lm)
 return out
def gen(st,s):
 o=2*s;om,ok=st[o],st[o+1];em,ek=st[2-o],st[3-o];fd=(2*s,2*s+1);lm=(0xF0000000,15)[s]
 en=em|ek;e=~(om|ok|em|ek)&M;P=((om,0,fd),(ok,1,(0,1,2,3)));cp=[];ms=[]
 for bb,kg,ds in P:
  for d in ds:
   cp+=jm(bb,d,st,s,kg,en,ek,e,lm)
   x=SF[d](bb)&e
   while x:
    b=x&-x;i=b.bit_length()-1;x-=b;ms.append(((i+SO[d]+((i>>2)&1),i),(),0))
 if cp:
  cp.sort(key=lambda m:-m[2]);return cp
 return ms
def ev(st):
 n=m=p=0
 for i,x in enumerate(st):
  c=x.bit_count();n+=c;m+=(100,175,-100,-175)[i]*c;q=(PM,PK,WM,PK)[i];g=1 if i<2 else-1
  while x:
   b=x&-x;p+=g*q[b.bit_length()-1];x-=b
 e=m+p
 if n<14:e+=m*(14-n)//16
 return e
def qs(st,s,a,b):
 Z[0]+=1
 if Z[0]>BD:raise Q
 v=ev(st)
 if s:v=-v
 if v>=b:return b
 if v>a:a=v
 mv=gen(st,s)
 if not mv or not mv[0][1]:return a
 for p,c,sc in mv:
  v=-qs(ap(st,s,p,c),1-s,-b,-a)
  if v>=b:return b
  if v>a:a=v
 return a
def ab(st,s,nc,d,a,b,pl):
 Z[0]+=1
 if Z[0]>BD:raise Q
 k=st+(s,nc);te=T.get(k);tm=0
 if te:
  if te[0]>=d and(te[1]==0 or(te[1]==1 and te[2]>=b)or(te[1]==2 and te[2]<=a)):return te[2]
  tm=te[3]
 if d<=0:return qs(st,s,a,b)
 mv=gen(st,s)
 if not mv:return pl-10000
 mv.sort(key=lambda m:(m==tm,m[2],m==K[pl]),reverse=True)
 bs=-100000;bmv=mv[0];ao=a
 for p,c,sc in mv:
  ns=ap(st,s,p,c);nn=0 if c else nc+1
  v=0 if nn>=40 else-ab(ns,1-s,nn,d-1,-b,-a,pl+1)
  if v>bs:bs=v;bmv=(p,c,sc)
  if bs>a:a=bs
  if a>=b:K[pl]=(p,c,sc);break
 f=2 if bs<=ao else 1 if bs>=b else 0
 T[k]=(d,f,bs,bmv)
 if len(T)>300000:T.clear()
 return bs
def c(st,s,nc,L):
 mv=gen(st,s);S=set(L)
 mv=[m for m in mv if''.join(N[i]for i in m[0])in S]
 if len(mv)<2:return mv[0][0]if mv else None
 n=sum(x.bit_count()for x in st)
 global BD;BD=(8000,6000,4000)[(n>=11)+(n>=18)]
 Z[0]=0;k=st+(s,nc);best=mv[0]
 for d in range(1,40):
  try:ab(st,s,nc,d,-100000,100000,0);best=T[k][3]
  except Q:break
 return best[0]
def y(p):
 b=[0]*4
 for i,ch in enumerate(p[:32]):
  if ch!='.':b['bBwW'.index(ch)]|=1<<i
 return(*b,0 if p[33]=='b' else 1,int(p[35:]))
U=os.environ.get('MAKEFUN_ENV_URL')
def post(p,d):
 return json.load(u.urlopen(U+p,json.dumps(d).encode()))
def m():
 while True:
  g=post('/game',{})
  if g['status']=='done':return
  while g['status']=='your_move':
   L=g['legal_moves']
   try:
    bm,bk,wm,wk,s,nc=y(g['position']);r=c((bm,bk,wm,wk),s,nc,L)
    m=''.join(N[i]for i in r)if r else L[0]
    if m not in L:m=L[0]
   except Exception:m=L[0]
   g=post('/move',{'game':g['game'],'move':m})
if __name__=='__main__':m()
