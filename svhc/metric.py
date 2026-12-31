import numpy as np
from collections import OrderedDict

def ToMemb(nod,N):
    h = np.array([-1]*N)

    nod = sorted(nod,key=lambda x:len(x),reverse=True)
    Hn = []
    sel = {}
    while True:
        c = 0
        for i in range(len(nod)):
            if i in sel: continue
            if not all(h[np.array(nod[i])]==-1): continue

            h[np.array(nod[i])]=c
            sel[i] = None
            c+=1

        h[h==-1] = np.arange(h.max()+1,(h==-1).sum()+h.max()+1)
        Hn.append(h)
        h = np.array([-1]*N)
        if len(sel)==len(nod):
            break

    Hn.append(np.arange(N))    
    return Hn

    
def StandardDendrogram(H):
	h = sorted(list(zip(*H)))
	h = list(map(list,h))

	for j in range(len(h[0])-1):
		k = OrderedDict.fromkeys(list(zip(*h))[j]).keys()
		k = dict(zip(k,range(len(k))))

		for i in range(len(h)):
			h[i][j] = k[h[i][j]]

	j = len(h[0])-1

	k = OrderedDict.fromkeys(list(zip(*h))[j]).keys()
	k = dict(zip(k,range(len(k))))

	h = sorted(h,key=lambda x:x[-1])

	for i in range(len(h)):
			h[i][j] = k[h[i][j]]
			
	h = list(map(np.array,zip(*h)))
	return h

def OrderArray(H):
    return np.array( list(zip(*sorted(zip(H[-1],range(len(H[0]))))))[1] )


def FiltMatrix(R, clust, method='average'):
    """Filter each off-diagonal pair at its smallest validated cluster."""
    reduce = {'average': np.mean, 'complete': np.min, 'single': np.max}
    if method not in reduce:
        raise ValueError("method must be 'average', 'complete' or 'single'")
    result = np.eye(len(R))
    assigned = np.eye(len(R), dtype=bool)
    for cluster in sorted(clust, key=len):
        # Only visit this cluster's submatrix. Sorting retains the original
        # row-major reduction order, even for a non-symmetric input.
        ids = np.unique(np.asarray(cluster, dtype=np.intp))
        i, j = np.nonzero(~assigned[np.ix_(ids, ids)])
        if len(i):
            rows, cols = ids[i], ids[j]
            result[rows, cols] = reduce[method](R[rows, cols])
            assigned[rows, cols] = True
    return result
