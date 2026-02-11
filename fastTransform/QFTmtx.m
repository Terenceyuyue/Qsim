function F = QFTmtx(N)

F = sparse(1/sqrt(N)*conj(dftmtx(N)));