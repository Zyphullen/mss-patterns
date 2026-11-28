orbits,grp=load('deck.sobj')
import itertools
# grp built as products: index bits correspond to sign changes on x_1..x_5 (j=1..5), in order of doubling
for w,o,s in orbits:
    for k,g in enumerate(grp):
        if k>0 and w*g==w:
            bits=[(k>>i)&1 for i in range(5)]
            print("stabilizer flips x_j for j in", [j+1 for j in range(5) if bits[j]], "(0-based coords; x_0 fixed)")
