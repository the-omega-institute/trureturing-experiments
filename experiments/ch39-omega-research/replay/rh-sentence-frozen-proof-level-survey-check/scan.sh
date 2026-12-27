#!/bin/sh
# 固定提交上“与类型层数有关的写法”的字面计数。只读上游仓库；只在本脚本所在目录写副本。
# 用法：sh scan.sh > scan.tsv     （同一条命令两次输出应相同）
# 每行：编号  名称  原文:文件/行/次  去注释:文件/行/次  正则  去注释后的头三处
set -eu
T=${T:?先把环境变量 T 设为上游仓库的检出目录}
C=${C:-5b9c2464e7a1cfcb9c92fb569ba213d67bc074ff}
P=D5/S3/Zeros/GRH
H=$(cd "$(dirname "$0")" && pwd)
S=$H/src
K=$H/code

# 1. 抄出固定提交的文件（已有就不再抄），并逐个核对 blob 编号。
if [ ! -d "$S/$P" ]; then
  mkdir -p "$S"
  git -C "$T" archive "$C" "$P" "$P.lean" | tar -x -C "$S"
fi
LC_ALL=C; export LC_ALL
git -C "$T" ls-tree -r "$C" -- "$P" "$P.lean" | awk '{print $4"\t"$3}' | sort > "$H/tree_ids.txt"
( cd "$S" && cut -f1 "$H/tree_ids.txt" | git hash-object --stdin-paths --no-filters ) > "$H/copy_ids.tmp"
cut -f2 "$H/tree_ids.txt" | cmp -s - "$H/copy_ids.tmp" || { echo "副本与固定提交不一致" >&2; exit 1; }
rm -f "$H/copy_ids.tmp"

# 2. 去掉注释、字符串内容与 import 行（保留行号）：-- 到行尾、可嵌套的 /- … -/、"…"。
#    import 行只在 J 组里按原文统计，免得模块路径里的 Limit、Modules 等混进别的计数。
rm -rf "$K"; mkdir -p "$K"
cut -f1 "$H/tree_ids.txt" > "$H/files.txt"
while IFS= read -r f; do
  mkdir -p "$K/$(dirname "$f")"
  awk '
  { s=$0; o=""
    while (length(s) > 0) {
      if (d > 0) {
        a=index(s,"/-"); b=index(s,"-/")
        if (a==0 && b==0) { s=""; break }
        if (b>0 && (a==0 || b<a)) { d--; s=substr(s,b+2) } else { d++; s=substr(s,a+2) }
      } else if (q) {
        # 在字符串里：找下一个未转义的引号
        while (length(s) > 0) {
          c=substr(s,1,1)
          if (c=="\\") { s=substr(s,3); continue }
          s=substr(s,2)
          if (c=="\"") { q=0; o=o "\""; break }
        }
      } else {
        l=index(s,"--"); a=index(s,"/-"); g=index(s,"\"")
        m=0
        if (l>0) { m=l; k=1 }
        if (a>0 && (m==0 || a<=m)) { m=a; k=2 }
        if (g>0 && (m==0 || g<m)) { m=g; k=3 }
        if (m==0) { o=o s; s=""; break }
        if (k==1) { o=o substr(s,1,m-1); s=""; break }
        if (k==2) { o=o substr(s,1,m-1); s=substr(s,m+2); d=1 }
        if (k==3) {
          if (m>1 && substr(s,m-1,3)=="'"'"'\"'"'"'") { o=o substr(s,1,m+1); s=substr(s,m+2) }
          else { o=o substr(s,1,m); s=substr(s,m+1); q=1 }
        }
      }
    }
    if (o ~ /^(public )?import /) o=""
    print o }' "$S/$f" > "$K/$f"
done < "$H/files.txt"

LC_ALL=C.UTF-8; export LC_ALL
g3() { # 目录 正则 -> 文件/行/次
  a=$( (cd "$1" && xargs grep -lE -- "$2" < "$H/files.txt" || true) | wc -l )
  b=$( (cd "$1" && xargs grep -hE -- "$2" < "$H/files.txt" || true) | wc -l )
  c=$( (cd "$1" && xargs grep -ohE -- "$2" < "$H/files.txt" || true) | wc -l )
  printf '%d/%d/%d' "$a" "$b" "$c"
}
row() { # 编号 名称 正则
  r=$(g3 "$S" "$3"); k=$(g3 "$K" "$3")
  e=$( (cd "$K" && xargs grep -nE -- "$3" < "$H/files.txt" || true) | awk -F: 'NR<=3 { sub(/^D5\/S3\/Zeros\/GRH\//,"",$1); printf "%s%s:%s", (NR>1?" ":""), $1, $2 }')
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$r" "$k" "$3" "$e"
}

echo "# 提交 $C 目录 $P（含终端文件 $P.lean）"
echo "# 文件 $(wc -l < "$H/files.txt")；原文字节 $(cd "$S" && xargs cat < "$H/files.txt" | wc -c)；原文行 $(cd "$S" && xargs cat < "$H/files.txt" | wc -l)；去注释后非空行 $(cd "$K" && xargs cat < "$H/files.txt" | grep -c '[^[:space:]]')"
printf '编号\t名称\t原文 文件/行/次\t去注释 文件/行/次\t正则\t头三处\n'

# A 层数语法
row A01 'universe 声明' '^[[:space:]]*universe\b'
row A02 '显式层参数 .{…}' '\.\{'
row A03 '  其中只含 0' '\.\{0([, ]+0)*\}'
row A04 '  其中含正数字' '\.\{([^}]*[^A-Za-z_0-9}])?[1-9][0-9]*[^}]*\}'
row A05 '  其中含名字（u、v、u_1、max、_）' '\.\{[^}]*[A-Za-z_][^}]*\}'
row A06 'Type u（名字）' '\bType [a-z][A-Za-z_0-9]*'
row A07 'Type*' '\bType\*'
row A08 'Type _' '\bType _'
row A09 'Type 数字' '\bType [0-9]'
row A10 'Type (…)' '\bType \('
row A11 'Sort（一切写法）' '\bSort\b'
row A12 'Type 一词（一切写法）' '\bType\b'
row A13 '层数的 max' '(\b(Type|Sort) \(max|\.\{[^}]*max)'
row A14 'imax' '\bimax\b'
row A15 '层数的 +n' '(\b(Type|Sort) \([a-z][A-Za-z_0-9]* *\+|\.\{[^}]*\+)'
# B 提升与小性
row B01 'ULift 一词' '\bULift\b'
row B02 '含 ulift/ULift 的名字' '[uU][lL]ift'
row B03 'PLift' '\bPLift\b'
row B04 'Small 一词' '\bSmall\b'
row B05 'SmallCategory' '\bSmallCategory\b'
row B06 'Shrink / EssentiallySmall / LocallySmall / UnivLE' 'Shrink|EssentiallySmall|LocallySmall|UnivLE'
# C 基数、序数、维数
row C01 'Cardinal 一词' '\bCardinal\b'
row C02 'Cardinal.mk 或 #…' '\bCardinal\.mk\b|#[A-Za-zℂℝℚℕ(]'
row C03 'cardinal 开头或含 cardinal 的名字' '[cC]ardinal'
row C04 'Module.rank' '\bModule\.rank\b'
row C05 'finrank' 'finrank'
row C06 'Ordinal' '\b[oO]rdinal\b|Ordinal'
row C07 'aleph0 / ℵ₀ / aleph / beth' 'aleph|ℵ|\bbeth|ℶ'
row C08 'aleph 除 aleph0 以外' 'aleph([^0]|$)|ℵ[^₀]|\bbeth'
row C09 '超越基、trdeg' 'ranscendence[_B]|\btrdeg\b|ranscendental'
row C10 '良序：WellOrderingRel、embeddingToCardinal、exists_wellFoundedLT、exists_wellOrder' 'WellOrderingRel|embeddingToCardinal|exists_wellFoundedLT|exists_wellOrder|IsWellOrder|linearOrderOfSTO'
row C11 '连续统、不可数、康托尔定理（不数 𝔠：源码里它是理想的变元名）' 'continuum|\b[uU]ncountable|\bcantor\b'
# D 范畴
row D01 'CategoryTheory 一词' '\bCategoryTheory\b'
row D02 '  其中 open 行' '^[[:space:]]*(open|namespace)\b.*\bCategoryTheory\b'
row D03 '[Category …]（对范畴量化）' '\[(Small|Large)?Category\b|\bCategory\*|\bCategory\.\{'
row D04 '⥤（函子类型）' '⥤'
row D05 '⟶（箭头）' '⟶'
row D06 '≫（合成；不数 ≪≫ₗ 一类等价的合成）' '(^|[^≪])≫'
row D07 'Functor / NatTrans 名字' '\b(Functor|NatTrans|NatIso)\b'
row D08 '取值为 Type 的函子 ⥤ Type' '⥤ *\(?Type\b'
row D09 '极限与余极限的名字' '\b([cC]o)?[lL]imit\b|\b[iI]s(Co)?[Ll]imit|\b[hH]as(Finite)?(Co)?[lL]imit|[pP]reserves[A-Za-z]*(Co)?[lL]imit'
row D10 'Sheaf / Presheaf（概形的结构层等）' '[sS]heaf'
row D11 'Grothendieck 拓扑、筛、覆盖' 'GrothendieckTopology|[pP]retopology|[pP]recoverage|\bSieve\b|\bPresieve\b'
row D12 'Ext（阿贝尔范畴）' '\bAbelian\.Ext\b|\bHasExt\b|\bExt\b'
row D13 '导出范畴、同调复形的导出' 'DerivedCategory|HomotopyCategory|ProjectiveResolution|InjectiveResolution|rightDerived|leftDerived'
row D14 'IsGrothendieckAbelian / Injective.ι / EnoughInjectives' 'IsGrothendieckAbelian|EnoughInjectives|Injective\.(ι|under)|EnoughProjectives'
row D15 'ModuleCat' '\bModuleCat\b'
row D16 'CommRingCat' '\bCommRingCat\b'
row D17 'CommAlgCat / CommAlg' '\bCommAlg(Cat)?\b'
row D18 'AddCommGrpCat / Ab' '\bAddCommGrpCat\b|\bAb\b'
row D19 'GrpCat / FiniteGrp / ProfiniteGrp 等' '\b(GrpCat|FiniteGrp|ProfiniteGrp|TopCat|CompHaus|Profinite|CommGrpCat)\b'
row D20 'Scheme / Over / Under / Spec' '\b(Scheme|Spec|Over|Under)\b'
row D21 'FullSubcategory / ObjectProperty' '\b(FullSubcategory|ObjectProperty)\b'
row D22 'Rep / Action（范畴）' '\b(Rep|Action)(\b|\.\{)'
row D23 '（余）可表：Coyoneda、yoneda' '[yY]oneda'
row D24 '伴随' 'Adjunction|⊣|\b(left|right)Adjoint\b|IsLeftAdjoint|IsRightAdjoint'
row D25 '本库的测试范畴' '\b(TestRing|TestOver|PadicTest|PerfectAlg|CrysTest|HodgeTest|HodgeTatePair|LineStage|PointFunctor|AbFunctor)\b'
row D26 'Scheme 一词' '\bScheme\b'
row D27 'Γ ⊣ Spec 一类：toSpecΓ、isoSpec、ΓSpec' 'toSpecΓ|isoSpec|ΓSpec'
row D28 '一般纤维积 pullback（范畴里的）' '\b(Limits\.)?pullback\.(fst|snd|lift|map|hom_ext|condition)|Limits\.pullback\b|\bIsPullback\b'
row D29 '仿射覆盖、开覆盖、粘合' 'affineCover|affineOpenCover|AffineOpenCover|openCover|OpenCover|glueMorphisms|finiteSubcover'
row D30 '乘积 ∏ᶜ、余积 ∐、Sigma.ι（范畴里的）' '∏ᶜ|∐|\bSigma\.(ι|desc)'
row D31 '宽推出、余极限用到的形状' 'WidePushout|widePushout|\bcoequalizer\b|\bpushout\b'
# E 类型族、递归、归纳
row E01 '→ Type' '→ *Type\b'
row E02 'ℕ → Type' 'ℕ → *Type\b'
row E03 ': Type := / : Type _ :=（取值为类型的定义）' '^[^∀∃λ]*: *Type( \*| _|\*| [0-9])? *:='
row E04 'Σ / Sigma / PSigma' "Σ|\\bP?Sigma\\b"
row E05 'structure / class / inductive 声明行' '^[[:space:]]*((noncomputable|private|protected|scoped|@\[[^]]*\]) )*(structure|class|inductive)\b'
row E06 'inductive（含 class inductive）' '^[[:space:]]*((noncomputable|private|protected|class|@\[[^]]*\]) )*inductive\b'
row E07 'mutual / coinductive' '\bmutual\b|\bcoinductive\b'
row E08 '递归子与良基递归' '\bWellFounded(LT|GT)?\.(fix|recursion|induction)\b|\bAcc\.rec|\bNat\.(strongRec|strongRecOn|rec|recOn)\b|termination_by|decreasing_by|\bbrecOn\b'
# F 商
row F01 'Quot 一词' '\bQuot\b'
row F02 'Quotient 一词' '\bQuotient\b'
row F03 'Setoid' '\bSetoid\b'
row F04 'Quot.sound / Quotient.sound' '\bQuot(ient)?\.sound\b'
row F05 'Trunc' '\bTrunc\b'
row F06 '⟦' '⟦'
# G 选择与存在
row G01 'Classical 一词' '\bClassical\b'
row G02 'Classical.choice / epsilon' '\bClassical\.(choice|epsilon)\b'
row G03 'Classical.choose / .choose / choose_spec' '\.choose(_spec)?\b'
row G04 'choose 策略' '(^|[^._[:alnum:]])choose[! ]'
row G05 '.some / Classical.arbitrary / Nonempty.some' '\.some\b|\barbitrary\b'
row G06 '佐恩 zorn' '[zZ]orn'
row G07 '极大理想、极小素理想的存在' 'exists_(le_)?maximal|exists_minimalPrimes|exists_isMaximal|exists_max_ideal|exists_le_prime'
row G08 '线性无关族扩成基' 'exists_(set_)?linearIndep|exists_maximal_linearIndep|exists_linearIndepOn_extension|extendLe|Basis\.(extend|ofVectorSpace)|chooseBasis'
row G09 'AlgebraicClosure' '\bAlgebraicClosure\b'
row G10 'IsAlgClosed.lift' '\bIsAlgClosed\.lift\b'
row G11 'ℂ 与别的域的环同构或嵌入' 'ℂ *(≃|→)\+\*|≃\+\* *ℂ|ℂ ≃'
row G12 '超滤、芽环' '[uU]ltrafilter|hyperfilter|\bGerm\b'
row G13 'epsilon（打开命名空间后直接写的也算）' '\bepsilon\b'
row G14 'skolem' '\bskolem\b'
row G15 'ofNonempty / indefiniteDescription' '\bofNonempty\b|ndefiniteDescription'
# H 公理、反射、占位
row H01 'sorry / admit / axiom / native_decide' '\bsorry\b|\badmit\b|^[[:space:]]*(private )?axiom\b|\bnative_decide\b'
row H02 'opaque / unsafe / partial def / implemented_by / extern' '\bopaque\b|\bunsafe\b|\bpartial def\b|implemented_by|@\[extern'
row H03 'ofReduceBool / reduceBool / trustCompiler' 'reduceBool|ReduceBool|trustCompiler'
row H04 'decide（策略）' '\bdecide\b'
row H05 'set_option 里的 bypass / debug' 'debug\.|skipKernelTC|bypass'
# I 对类型的量化
row I01 '∀ … Type' '∀[^,∃]*\bType\b'
row I02 '∃ … Type' '∃[^,∀]*\bType\b'
row I03 '{… : Type…} / (… : Type…) 绑定' '[({⦃][^(){}⦃⦄:]*: *Type\b'
row I04 '[Field …] 绑定' '\[Field\b'
row I05 '[CommRing …] 绑定' '\[CommRing\b'
row I06 '∀/∃ 后面直接取打包对象' '[∀∃][^,]*: *(CommRingCat|CommAlg|CommAlgCat|PerfectAlg|TestRing|TestOver|PadicTest|CrysTest|HodgeTest|ModuleCat|EtaleChart|LineStage)\b'
# K 与层数有关的其余 Mathlib 构造（作“Mathlib 一侧”的表用）
row K01 'MvPolynomial' '\bMvPolynomial\b'
row K02 'Polynomial 或 [X]' '\bPolynomial\b|\[X\]'
row K03 'Finsupp / →₀' '→₀|\bFinsupp\b'
row K04 'MonoidAlgebra / AddMonoidAlgebra' 'MonoidAlgebra|mapDomainRingEquiv|mapRingEquiv'
row K05 'FreeAbelianGroup' '\bFreeAbelianGroup\b'
row K06 'FreeCommRing' '\bFreeCommRing\b'
row K07 'TensorProduct / ⊗' '⊗|\bTensorProduct\b'
row K08 'ExteriorAlgebra / ⋀' '\bExteriorAlgebra\b|⋀'
row K09 'DirectSum / ⨁' '\bDirectSum\b|⨁'
row K10 'Localization、Away、AtPrime' '\bLocalization\b|\bAway\b|\bAtPrime\b'
row K11 'FractionRing' '\bFractionRing\b'
row K12 'ResidueField' '\bResidueField\b'
row K13 'AdjoinRoot' '\bAdjoinRoot\b'
row K14 'AdicCompletion' '\bAdicCompletion\b'
row K15 'WittVector' '\bWittVector\b|𝕎'
row K16 'PreTilt / tilt' '\bPreTilt\b|\btilt\b'
row K17 'PerfectClosure / Perfection' '\bPerfectClosure\b|\bPerfection\b'
row K18 'Germ' '\bGerm\b'
row K19 'hyperfilter / Ultrafilter' 'hyperfilter|\bUltrafilter\b'
row K20 'PrimeSpectrum' '\bPrimeSpectrum\b'
row K21 'Ideal' '\bIdeal\b'
row K22 'ValuationSubring' '\bValuationSubring\b'
row K23 'PadicAlgCl' '\bPadicAlgCl\b'
row K24 'ℂ_[p]' 'ℂ_\['
row K25 'Completion（一致完备化）' '\bCompletion\b'
row K26 'IntermediateField' '\bIntermediateField\b'
row K27 'Gal(…)' 'Gal\('
row K28 'TopologicalSpace' '\bTopologicalSpace\b'
row K29 'MeasurableSpace' '\bMeasurableSpace\b'
row K30 'Measure' '\bMeasure\b'
row K31 'Filter / ∀ᶠ / ∃ᶠ / Tendsto' '\bFilter\b|∀ᶠ|∃ᶠ|\bTendsto\b'
row K32 'Set / ⋃ / ⋂' '\bSet\b|⋃|⋂'
row K33 'Finset' '\bFinset\b'
row K34 'Submodule' '\bSubmodule\b'
row K35 'RestrictedProduct、AdeleRing 等' 'RestrictedProduct|Πʳ|AdeleRing'
row K36 'Representation' '\bRepresentation\b'
row K37 'TrivSqZeroExt' '\bTrivSqZeroExt\b'
row K38 'PowerSeries / MvPowerSeries' '\b(Mv)?PowerSeries\b|⟦X⟧'
# J 导入（按原文；code/ 里已去掉 import 行，所以第二列恒为 0）
row J01 'import Mathlib（整体）' '^(public )?import Mathlib[[:space:]]*$'
row J02 'import Mathlib.…（单个模块）' '^(public )?import Mathlib\.'


# 4. 分布（都在去注释的副本上算）。
#    “大范畴写法”= 出现 ⥤、对范畴的量化 [Category …] 或本库的测试范畴名。
BIG='⥤|\[(Small|Large)?Category\b|\bCategory\*|\bCategory\.\{|\b(TestRing|TestOver|PadicTest|PerfectAlg|CrysTest|HodgeTest|HodgeTatePair|LineStage|PointFunctor|AbFunctor)\b'
ARROW='⥤|⟶|(^|[^≪])≫'
( cd "$K" && xargs grep -lE -- "$BIG" < "$H/files.txt" || true ) | sort > "$H/f_big.txt"
( cd "$K" && xargs grep -lE -- "$ARROW" < "$H/files.txt" || true ) | sort > "$H/f_arrow.txt"
( cd "$K" && xargs grep -lE -- '\bCategoryTheory\b' < "$H/files.txt" || true ) | sort > "$H/f_cat.txt"
echo "# 大范畴写法的文件数：$(wc -l < "$H/f_big.txt")；按目录："
sed 's/^D5\/S3\/Zeros\/GRH\///' "$H/f_big.txt" | awk -F/ '{ d=($1=="Lib")?$1"/"$2"/"$3:$1; n[d]++ } END { for (d in n) printf "#   %s\t%d\n", d, n[d] }' | sort
echo "# 各顶层目录：文件数 / 其中有大范畴写法 / 其中有箭头记号（⥤、⟶、≫）"
awk -v B="$H/f_big.txt" -v A="$H/f_arrow.txt" '
  function top(f,  a) { sub(/^D5\/S3\/Zeros\/GRH\//,"",f); split(f,a,"/"); if (a[1]=="Lib") return a[1]"/"a[2]; if (a[1]=="New") return "New"; if (a[1]=="D5") return "GRH.lean"; return a[1] }
  BEGIN { while ((getline l < B) > 0) b[l]=1; while ((getline l < A) > 0) r[l]=1 }
  { t=top($0); n[t]++; if ($0 in b) x[t]++; if ($0 in r) y[t]++ }
  END { for (t in n) printf "#   %s\t%d\t%d\t%d\n", t, n[t], x[t]+0, y[t]+0 }' "$H/files.txt" | sort
echo "# 出现 CategoryTheory 一词但没有任何箭头记号的文件（只打开了命名空间，或只提到实例名）："
comm -23 "$H/f_cat.txt" "$H/f_arrow.txt" | sed 's/^/#   /'
echo "# 有箭头记号但没有 CategoryTheory 一词的文件："
comm -13 "$H/f_cat.txt" "$H/f_arrow.txt" | sed 's/^/#   /'
