function iF = iQFTmtx(N)

iF = sparse(1/sqrt(N)*dftmtx(N));