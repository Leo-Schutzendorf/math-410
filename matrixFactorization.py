import numpy as np

def LDLt(A):
    n = len(A)
    D = np.zeros((n,n))
    L = np.zeros((n,n))
    v = np.zeros((n)).T

    for i in range(n):
        for j in range(i-1):
            v[j]=L[i][j]*D[j][j]

        stepThreeSummation = sum([L[i][j]*v[j] for j in range(i-1)])
        D[i][i]=A[i][i]-stepThreeSummation
        
        for j in range(i+1,n):
            stepFourSummation = sum([L[j][k]*v[k] for k in range(i-1)])
            L[j][i]=(A[j][i]-stepFourSummation)-D[i][i]

    return L,D

def cholesky (A):
    n=len(A)
    L = np.zeros((n,n))
    L[1][1]=np.sqrt(A[1][1])

    for j in range(2,n):
        L[j][1]=A[j][1]/L[1][1]

    for i in range(2,n-1):
        sumStep4 = sum([L[i][k]**2 for k in range(i-1)])
        L[i][i] = np.sqrt(A[i][i]-sumStep4)

        for j in range (i+1,n):
            sumStep5 = sum([L[i][k]*L[j][k] for k in range(i-1)])
            L[j][i] = (A[j][i]-sumStep5)/L[i][i]
    
    sumStep6 = sum([L[n-1][k]*L[n-1][k] for k in range(n-1)])
    L[n-1][n-1]=np.sqrt(A[n-1][n-1]-sumStep6)

    return L

Q5partC = np.array(([4,1,-1,0],[1,3,-1,0],[-1,-1,5,2],[0,0,2,4]))
Q5partD = np.array(([6,2,1,-1],[2,4,1,0],[1,1,4,-1],[-1,0,-1,3]))

print("c. ")
print(cholesky(Q5partC))
print("d. ")
print(cholesky(Q5partD))