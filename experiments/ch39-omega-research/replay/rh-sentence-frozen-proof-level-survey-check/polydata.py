# 定义与结构体（不是引理）里，对“带结构的任意类型”的量词：∀ {X} [Class X]、∀ X [Class X]、fun/λ 同样不计。只读 code/，输出确定。
# 用法：python3 -I polydata.py > polydata.txt    供人工区分：在 Prop 里的不花代价；在数据里的会抬高级。
import re
H=__file__.rsplit('/',1)[0]
start=re.compile(r'^(?:@\[[^\]]*\]\s*)?(?:private |protected |noncomputable |nonrec |local |scoped )*(lemma|theorem|def|abbrev|instance|structure|class inductive|class abbrev|class|inductive)\b\s*(?:\(priority[^)]*\)\s*)?([^\s:({\[⦃]+)?')
other=re.compile(r'^(?:variable|open|end|namespace|section|attribute|set_option|universe|noncomputable section|omit|include|seal|unseal|deriving|local|scoped|export)\b')
cls=r'(?:CommRing|Ring|Field|Group|CommGroup|AddCommGroup|AddGroup|Fintype|Finite|Category|SmallCategory|Module|Algebra|TopologicalSpace|Semiring|CommSemiring|Monoid|AddMonoid|Preorder|PartialOrder|LinearOrder|MeasurableSpace|NormedField|NormedAddCommGroup|DecidableEq|IsAICLocal|Nontrivial|CMType|IsLocalRing)'
q=re.compile(r'∀[^,↦]*?\[[^\]]*?\b'+cls+r'(?:\.\{[^}]*\})?\s+[^\]]*\]')
ty=re.compile(r'∀[^,↦]*?:\s*(?:Type|Sort)\b')
n=0
for f in open(H+'/files.txt').read().split():
    L=open(H+'/code/'+f,encoding='utf-8').read().split('\n'); i=0
    while i<len(L):
        m=start.match(L[i])
        if not m: i+=1; continue
        j=i+1
        while j<len(L) and not start.match(L[j]) and not other.match(L[j]): j+=1
        if m.group(1) not in('lemma','theorem'):
            t=' '.join(x.strip() for x in L[i:j])
            h=[x.group(0) for x in q.finditer(t)]+[x.group(0) for x in ty.finditer(t)]
            if h:
                n+=1; print('%s:%d\t%s %s\t%s'%(f.replace('D5/S3/Zeros/GRH/',''),i+1,m.group(1),m.group(2) or '（无名）',' ｜ '.join(y[:110] for y in h)))
        i=j
print('# %d 条'%n)
