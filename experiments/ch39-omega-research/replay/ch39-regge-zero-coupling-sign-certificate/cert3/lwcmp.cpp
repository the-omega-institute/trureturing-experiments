// writes log w0 (first program) for the points of a file
#include "pairx.h"
int main(int argc,char**argv){ double lam=atof(argv[1]); FILE*f=fopen(argv[2],"rb"),*o=fopen(argv[3],"wb"); double q[10],l; while(fread(q,8,10,f)==10){ if(!lw0(q,lam,l)) l=-1e300; fwrite(&l,8,1,o); } fclose(f); fclose(o); }
