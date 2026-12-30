import sympy as s
a,b,c,R=s.symbols('a b c R',real=True);W=a+b+c;U=a*b+a*c+b*c;V=a*b*c
P=(81*U**2-324*V*W+648*W)*R**4+(432*U*V-864*U-1728*W**2)*R**3+5184*U*W*R**2+(-3072*U**2-1536*V*W+3072*W)*R+2048*U*V-4096*U+1024*W**2
G=4*b**3*(b**3-1)*(a-c)**2+12*b**4*(a*a*c*c-a-c)+6*a*b*c*(3*a*b+3*b*c-a*c)+(a-c)**2+6*a*b+9*b*b+6*b*c
assert s.expand(P.subs(R,8*b/3)-1024*G)==0
assert s.expand(a*a*c*c-a-c-((a-c)*(c*c*(a+c)-1)+c*(c**3-2)))==0
print('Exact physical boundary positivity decomposition PASS')
