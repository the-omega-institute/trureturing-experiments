# 在有箭头的文件里找“自己引用自己”的声明（结构递归、well-founded 递归）。只读 code/。
import re,sys
H=__file__.rsplit('/',1)[0]
start=re.compile(r'^(?:@\[[^\]]*\]\s*)?(?:private |protected |noncomputable |nonrec |partial |unsafe |scoped |local )*(lemma|theorem|def|abbrev|instance|structure|class|inductive)\b\s*(?:\(priority[^)]*\)\s*)?([^\s:({\[⦃]+)?')
other=re.compile(r'^(?:variable|open|end|namespace|section|attribute|set_option|universe|noncomputable section|omit|include|seal|unseal|deriving|local|scoped|export|initialize|macro|notation|infix|prefix|postfix|syntax|run_cmd|#)\b')
n=0;hits=[]
for f in open(H+'/'+sys.argv[1]).read().split():
    L=open(H+'/code/'+f,encoding='utf-8').read().split('\n')
    i=0
    while i<len(L):
        m=start.match(L[i])
        if m and m.group(2) and m.group(1) in('lemma','theorem','def','abbrev','instance'):
            j=i+1
            while j<len(L) and not start.match(L[j]) and not other.match(L[j]): j+=1
            n+=1
            name=m.group(2).split('.{')[0]
            short=name.split('.')[-1]
            body='\n'.join(L[i:j]); body=body[body.find(name)+len(name):]
            if len(short)>1:
                for k,l in enumerate(body.split('\n')):
                    if re.search(r'(?<![\w.\u00b7»])'+re.escape(short)+r'(?![\w\'!?₀-₉])',l) or re.search(r'(?<![\w.])'+re.escape(name)+r'(?![\w\'!?₀-₉])',l):
                        hits.append((f.replace('D5/S3/Zeros/GRH/',''),i+1+k,m.group(1),name,l.strip()[:110]))
            i=j
        else: i+=1
print('声明',n,'  自引用行',len(hits))
for h in hits: print('%s:%d\t%s %s\t%s'%h)
