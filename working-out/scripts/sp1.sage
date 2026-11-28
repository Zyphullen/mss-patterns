import itertools
# forms in (W,Y1,Y2): L1..L6, W ; squares x0..x5, w
M=matrix(QQ,[[1,-1,0],[1,1,0],[1,0,-1],[1,0,1],[1,-1,-1],[1,1,1],[1,0,0]])
names=['x0','x1','x2','x3','x4','x5','w']
K=M.left_kernel(); print("relation space dim",K.dimension())
for k in [3,4]:
    for S in itertools.combinations(range(7),k):
        sub=M.matrix_from_rows(S)
        if sub.rank()<k and all(M.matrix_from_rows([i for i in S if i!=j]).rank()==k-1 for j in S):
            v=sub.left_kernel().basis()[0]; v=v/gcd(list(v))* (1 if v[0]>0 else -1)
            rel=' + '.join(f"({c})*{names[i]}^2" for c,i in zip(v,S))
            disc=prod(v)
            print(k, rel, "= 0   disc(prod coeffs) =",disc, " square?" , (disc if k%2==0 else -disc).is_square() if k==4 else "")
# primes where extra circuits appear (bad reduction)
for p in [2,3,5,7]:
    Mp=M.change_ring(GF(p)); extra=[]
    for S in itertools.combinations(range(7),3):
        if Mp.matrix_from_rows(S).rank()<3 and M.matrix_from_rows(S).rank()==3: extra.append([names[i] for i in S])
    print("p",p,"new rank-3 relations mod p:",extra)
