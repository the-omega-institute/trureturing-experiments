# 每一步可能更换“类型”的归纳，全部 813 个文件。只读 code/，输出确定。
# 用法：python3 -I typeind.py > typeind.txt
# 甲：induction … generalizing 后面的名字里，有本声明或本文件 variable 中当类型用的变元。
# 乙：声明里既有归纳或递归，又有对“带结构的任意类型”的全称量词（∀ … [Class X]，或 ∀ … : Type）。
# 丙：声明里既有归纳或递归（含自己引用自己、termination_by），又断言“存在一个类型”（∃ … : Type，或 ∃ … (_ : Class X)）。
# 第三列标出文件有没有箭头（f_arrow.txt）：有箭头的文件里，归纳与递归已在 induct.txt 逐行列出。
import re
H=__file__.rsplit('/',1)[0]
arrow=set(open(H+'/f_arrow.txt').read().split())
start=re.compile(r'^(?:@\[[^\]]*\]\s*)?(?:private |protected |noncomputable |nonrec |local |scoped )*(lemma|theorem|def|abbrev|instance|structure|class|inductive|example)\b\s*(?:\(priority[^)]*\)\s*)?([^\s:({\[⦃]+)?')
other=re.compile(r'^(?:variable|open|end|namespace|section|attribute|set_option|universe|noncomputable section|omit|include|seal|unseal|deriving|local|scoped|export)\b')
cls=r'(?:CommRing|Ring|Field|Group|CommGroup|AddCommGroup|AddGroup|Fintype|Finite|Category|SmallCategory|Module|Algebra|TopologicalSpace|Semiring|CommSemiring|Monoid|CommMonoid|AddMonoid|Preorder|PartialOrder|LinearOrder|MeasurableSpace|NormedField|NormedAddCommGroup|NormedSpace|InnerProductSpace|DecidableEq|Nonempty|Nontrivial|CMType|CMOver|IsLocalRing|NumberField|EmbeddedNumberField|PerfectRing|WeilData)'
ind=re.compile(r"\binduction'?|\bstrongRec\w*|\bstrongRecOn\b|\.rec\b|\bNat\.rec\b|\ble_induction\b|\bfun_induction\b|\binduction_on\w*|\bInductionOn\b|\bstrongInductionOn\b|\bfix\b|\btermination_by\b")
gen=re.compile(r'generalizing((?:\s+[^\s;<()]+)+)')
q=re.compile(r'∀[^,↦]*?\[[^\]]*?\b'+cls+r'(?:\.\{[^}]*\})?\s+[^\]]*\]')
ty=re.compile(r'∀[^,↦]*?:\s*(?:Type|Sort)\b')
ex=re.compile(r'∃[ᵉ!]?[^,]*?:\s*(?:Type|Sort)\b')
ec=re.compile(r'∃[ᵉ!]?[^,]*?\(\s*\w*\s*:\s*'+cls+r'(?:\.\{[^}]*\})?\s+[^)]*\)')
eb=re.compile(r'∃[ᵉ!]?[^,]*?:\s*(?:CommRingCat|CommAlgCat|CommAlg|ModuleCat|AlgCat|GrpCat|AddCommGrpCat|Ab|PadicTest|PerfectAlg|TestRing|TestOver|HodgeTest|CrysTest|Scheme|DiscreteModule|PadicRep)\b')
LET=((65,90),(97,122),(0x3b1,0x3c9),(0x391,0x3a9),(0x1d538,0x1d56b),(0x1d49c,0x1d4cf))   # A-Z a-z α-ω Α-Ω 𝔸-𝕫 𝒜-𝓏
def isname(w):   # 一个字母，后面只有下标数字 ₀-₉ 与撇号
    return any(x<=ord(w[0])<=y for x,y in LET) and all(0x2080<=ord(c)<=0x2089 or c=="'" for c in w[1:])
def typevars(t):
    v=set()
    for m in re.finditer(r'[{(⦃]\s*([^:{}()\[\]⦃⦄]+?)\s*:\s*(?:Type|Sort)\b',t): v|=set(m.group(1).split())
    for m in re.finditer(r'\[\s*(?:\w+\s*:\s*)?(?:@)?'+cls+r'(?:\.\{[^}]*\})?\s+([^\]]*)\]',t):
        for w in re.findall(r"[^\s()]+",m.group(1)):
            if isname(w): v.add(w)
    return v
n={'甲':0,'乙':0,'丙':0}; m_={'甲':0,'乙':0,'丙':0}; nd=0
for f in open(H+'/files.txt').read().split():
    L=open(H+'/code/'+f,encoding='utf-8').read().split('\n'); s=f.replace('D5/S3/Zeros/GRH/','')
    glob=set(); i=0
    def out(k,ln,nm,h):
        n[k]+=1; a='有箭头' if f in arrow else '无箭头'; m_[k]+=(f not in arrow)
        print('%s\t%s:%d\t%s\t%s\t%s'%(k,s,ln,a,nm,h))
    while i<len(L):
        if L[i].startswith('variable'):
            j=i+1
            while j<len(L) and L[j][:1] in (' ','\t'): j+=1
            glob|=typevars(' '.join(L[i:j])); i=j; continue
        m=start.match(L[i])
        if not m: i+=1; continue
        j=i+1
        while j<len(L) and not start.match(L[j]) and not other.match(L[j]): j+=1
        t=' '.join(x.strip() for x in L[i:j]); nm=m.group(2) or '（无名）'
        head=L[i][m.end():]+' '+' '.join(x.strip() for x in L[i+1:j]); last=nm.split('.')[-1]
        self_=len(last)>3 and re.search(r"(?<![\w.'])(?:\w+\.)*"+re.escape(last)+r"(?![\w'])",head) is not None
        rec=ind.search(t) is not None
        if rec: nd+=1
        if rec:
            tv=glob|typevars(t); hit=set()
            for g in gen.finditer(t):
                for w in g.group(1).split():
                    if w in tv: hit.add(w)
            if hit: out('甲',i+1,nm,' '.join(sorted(hit)))
            h=[x.group(0) for x in q.finditer(t)]+[x.group(0) for x in ty.finditer(t)]
            if h: out('乙',i+1,nm,' ｜ '.join(y[:100] for y in h[:3]))
        if rec or self_:
            h=[x.group(0) for r in (ex,ec,eb) for x in r.finditer(t)]
            if h: out('丙',i+1,nm,' ｜ '.join(y[:100] for y in h[:3]))
        i=j
print('# 含归纳或递归的声明 %d 条；'%nd+'；'.join('%s %d 条，其中 %d 条在没有箭头的文件里'%(k,n[k],m_[k]) for k in n))
