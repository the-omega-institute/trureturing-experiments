# structure/class 的字段里存放类型、类型族、打包对象族的地方（去注释副本）。只读，输出确定。
# 用法：python3 -I structfields.py > structfields.txt     先运行 scan.sh
# A 段：字段行里写出 Type、范畴名，或类型写成 “_” 的行。
# B 段：没写类型的字段名，又是同一结构体里某个实例字段的参数（例如 (O) [commRing : CommRing O]）。
# C 段：字段的类型是“… → 打包对象”，或带参数的打包对象字段。
# 三段都会有误报（命题字段里量化的变元、数、测度），要人工看。
import re,os
H=os.path.dirname(os.path.abspath(__file__))
P='D5/S3/Zeros/GRH/'
files=[l.strip() for l in open(H+'/files.txt',encoding='utf-8')]
st=re.compile(r'^(?:@\[[^\]]*\]\s*)*(?:(?:noncomputable|private|protected|scoped|local)\s+)*(structure|class)\b(?!\s+(?:inductive|abbrev))')
pat=re.compile(r'\bType\b|→ _\s*$|: _\s*$|\bCategory\b|\bCommAlg\b|\bCommRingCat\b|\bModuleCat\b')
B='Over|Ab|AddCommGrpCat|CommRingCat|ModuleCat|CommAlg|CommAlgCat|Scheme|FiniteGrp|Grp|AbFunctor|PadicTest|HodgeTest|BesselSystem'
fam=re.compile(r'→ *(%s)\b|_[A-Za-zα-ω]* *: *(%s)\b'%(B,B))
A=[];Bs=[];Cs=[];ns=0
for f in files:
    L=open(H+'/code/'+f,encoding='utf-8').read().split('\n')
    i=0
    while i<len(L):
        if st.match(L[i]):
            ns+=1; j=i+1
            while j<len(L) and L[j]!='' and L[j][0].isspace(): j+=1
            body='\n'.join(L[i:j]); k=body.find('where')
            head='  ['+L[i][:46].strip()+'] '
            if k>=0:
                fld=body[k+5:]; off=body[:k].count('\n')
                for d,t in enumerate(fld.split('\n')):
                    w=f.replace(P,'')+':'+str(i+1+off+d)+head+t.strip()[:110]
                    if pat.search(t): A.append(w)
                    if fam.search(t): Cs.append(w)
                names=[]
                for m in re.finditer(r'[({]([^(){}:\[\]]+)[)}]',fld):
                    names+=[x for x in m.group(1).split() if re.match(r"^[^\W\d][\w'!?]*$",x)]
                inst=re.findall(r'\[([^\[\]]*(?:\[[^\[\]]*\][^\[\]]*)*)\]',fld)
                for x in dict.fromkeys(names):
                    h=[' '.join(t.split()) for t in inst if re.search(r'(?<![\w.])'+re.escape(x)+r'(?![\w.])',t.split(':',1)[-1])]
                    if h: Bs.append(f.replace(P,'')+':'+str(i+1)+head+x+'  <-  '+'; '.join(h)[:120])
            i=j
        else: i+=1
for n,t,x in (('A','写出类型、范畴，或类型为 _ 的字段行',A),('B','没写类型、却带实例字段的字段名',Bs),('C','打包对象的族',Cs)):
    print('## %s  %s：%d'%(n,t,len(x)))
    for w in x: print(w)
print('# structure/class 声明 %d 条（不含 class inductive、class abbrev）'%ns)
