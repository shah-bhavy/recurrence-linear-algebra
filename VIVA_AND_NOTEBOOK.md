# Notebook and viva (copy by hand; understand first)
1. Write Fibonacci F0=0, F1=1; F(n+1)=F(n)+F(n-1). Add equation F(n)=1F(n)+0F(n-1). Matrix A=[[1,1],[1,0]], vector [F1,F0]=[1,0]. A^2=[[2,1],[1,1]], A^4=[[5,3],[3,2]], A^5=[[8,5],[5,3]]. A^5[1,0]^T=[8,5]^T, F5=5.
2. det(A-lambda I)=lambda^2-lambda-1=0. alpha=(1+sqrt(5))/2; beta=(1-sqrt(5))/2. From x-lambda*y=0 choose y=1, x=lambda. P=[[alpha,beta],[1,1]], D=diag(alpha,beta), P inverse=[[1,-beta],[-1,alpha]]/sqrt(5). D=P^-1 A P; A^n=P D^n P^-1. Multiply by [1,0]^T and take second component: F(n)=(alpha^n-beta^n)/sqrt(5).
3. 3x3 handwritten case: T0=0,T1=0,T2=1; A=[[1,1,1],[1,0,0],[0,1,0]], v=[1,0,0]^T. Av=[1,1,0]^T, A^2v=[2,1,1]^T, A^3v=[4,2,1]^T; T5=4. Characteristic polynomial lambda^3-lambda^2-lambda-1. Dominant root ~1.8393.
4. Explain UIVE: understand on paper, implement, validate against hand result and NumPy, explain why.

# Viva
- Why companion matrix? First row computes next term; lower rows shift history.
- Why [1,0]? Newer initial term first, F1=1 and F0=0.
- Why matrix power? Each power advances state, squaring cuts number of matrix operations.
- Why eigenvalues? Diagonalisation and potential growth, not exact big integer computation.
- Why SQLite TEXT? Huge integers exceed database integer size.
- Why loop vs DP? Loop keeps a deque, DP stores computed values; rolling DP limits memory for big n.
- Why not NumPy eig? Handbook requires from-scratch algorithms; NumPy validates.
- What if repeated roots? Companion matrix can be non-diagonalisable; exact matrix power still works.
- What is real-world use? Loan balances, population and filters can follow recurrences.

# Presentation split
Member 1 slides 1–3; math lead slides 4–7; member 3 slide 8; member 4 slides 9–10 and demo. Roles and actual contributions must be filled honestly.
