# 每一类写法命中的行里，有多少行只在 open、attribute 一类命令里（含续行；不算带 in 的单条作用）。只读 code/、scan.tsv，输出确定。
# 用法：python3 -I cmdlines.py > cmdlines.tsv        逐类列表，并核对总行数与 scan.tsv 相同
#       python3 -I cmdlines.py 编号 [-v]              列出这一类的命令行；加 -v 列出全部行
import re,sys
H=__file__.rsplit('/',1)[0]
cmd=re.compile(r'^(open|attribute|seal|unseal|local|scoped|export|set_option|omit|include)\b')
rows=[l.rstrip('\n').split('\t') for l in open(H+'/scan.tsv',encoding='utf-8') if re.match(r'^[A-Z]\d\d\t',l)]
files=open(H+'/files.txt').read().split()
text=[]
for f in files:
    cur=''
    for i,l in enumerate(open(H+'/code/'+f,encoding='utf-8').read().split('\n'),1):
        if l and not l[0].isspace(): cur=l
        if l.strip(): text.append((f.replace('D5/S3/Zeros/GRH/',''),i,l,bool(cmd.match(cur)) and not re.search(r'\sin\b',cur)))
def py(r): return r.replace('[:space:]',r'\s').replace('._[:alnum:]',r'.\w')   # 只有这两种 POSIX 写法
if len(sys.argv)>1:
    r=re.compile(py([x[4] for x in rows if x[0]==sys.argv[1]][0]))
    for f,i,l,c in text:
        if r.search(l) and (c or '-v' in sys.argv): print('%s%s:%d\t%s'%('命令 ' if c else '',f,i,l.strip()[:150]))
    sys.exit()
print('编号\t名称\t行\t其中只在命令里的行\t总行数与 scan.tsv')
bad=0
for x in rows:
    r=re.compile(py(x[4])); h=[t for t in text if r.search(t[2])]
    want=int(x[3].split('/')[1]); ok=(len(h)==want); bad+=not ok
    print('%s\t%s\t%d\t%d\t%s'%(x[0],x[1],len(h),sum(t[3] for t in h),'相同' if ok else '不同（%d）'%want))
print('# 与 scan.tsv 不同的类别：%d'%bad)
