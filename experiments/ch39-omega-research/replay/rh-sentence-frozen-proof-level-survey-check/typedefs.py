# 找“结果类型写明为 Type/Sort/打包对象”的定义，并标出用模式匹配或递归子写的那些。只读。
import re,sys,io
root=__import__('os').path.dirname(__import__('os').path.abspath(__file__))
files=[l.strip() for l in open(root+'/files.txt',encoding='utf-8')]
kw=re.compile(r'^(?:@\[[^\]]*\]\s*)*(?:(?:noncomputable|private|protected|scoped|local|irreducible|unsafe)\s+)*(def|abbrev|instance|irreducible_def)\b')
top=re.compile(r'^(?:@\[|def|abbrev|instance|lemma|theorem|structure|class|inductive|noncomputable|private|protected|open|variable|namespace|end|section|attribute|local|scoped|omit|include|universe|set_option|export|example|deriving|/--|macro|syntax|notation|infix|prefix|postfix|elab|run_cmd|alias)')
tgt=re.compile(r':\s*(?:[^:=|]*→\s*)?(?:_root_\.)?(Type(?:\s*(?:\*|_|\d+|[a-z]\w*|\([^)]*\)))?|Sort\b\S*|ModuleCat\b[^:=|]*|CommRingCat\S*|CommAlgCat\b[^:=|]*|CommAlg\b[^:=|]*|AlgCat\b[^:=|]*|AddCommGrpCat\S*|Ab\S*|Rep\b[^:=|]*|PerfectAlg\b[^:=|]*|PadicTest\b[^:=|]*|Submodule\b.*NOPE)\s*(:=|\||where|$)')
n=0;hits=[];rec=[]
for f in files:
    L=open(root+'/code/'+f,encoding='utf-8').read().split('\n')
    i=0
    while i<len(L):
        m=kw.match(L[i])
        if not m: i+=1; continue
        j=i+1
        while j<len(L) and not (L[j] and not L[j][0].isspace() and top.match(L[j])): j+=1
        body='\n'.join(L[i:j]); n+=1
        # 头部：到第一个不在括号里的 := 或行首/空格后的 |
        d=0;k=0;end=len(body)
        while k<len(body):
            c=body[k]
            if c in '([{⟨⦃': d+=1
            elif c in ')]}⟩⦄': d-=1
            elif d==0 and body.startswith(':=',k): end=k; break
            elif d==0 and c=='|' and k>0 and body[k-1] in ' \n': end=k; break
            k+=1
        head=re.sub(r'\s+',' ',body[:end]).strip()
        sep=body[end:end+2]
        mm=tgt.search(head+' '+(sep if sep.startswith(':=') else '|' if sep.startswith('|') else ''))
        if mm and mm.end()>=len(head)-1:
            rest=body[end:]
            isrec = sep.startswith('|') or re.search(r'\.rec\b|\.recOn\b|\.fix\b|\bmatch\b|Nat\.rec|\.casesOn\b|\.elim\b',rest) is not None
            hits.append((f.replace('D5/S3/Zeros/GRH/',''),i+1,head[:150],isrec))
        i=j
print('# 定义（def/abbrev/instance）共 %d 条；结果类型写明为类型或打包对象的 %d 条；其中用模式匹配或递归子的 %d 条'%(n,len(hits),sum(h[3] for h in hits)))
for h in hits: print(('R ' if h[3] else '- ')+'%s:%d  %s'%h[:3])
