import numpy as np


def jacobi(A, b_T, XO_T = np.zeros((len(A), 1)), TOL, N):
    k = 1
    n = len(A)

    # Flatten inputs into 1D arrays so indexing works cleanly
    XO = XO_T.flatten().astype(float)
    b = b_T.flatten().astype(float)
    x = np.zeros(n, dtype=float)

    while k <= N:
        for i in range(n):
            summation = sum(A[i][j] * XO[j] for j in range(i)) + sum(
                A[i][j] * XO[j] for j in range(i + 1, n)
            )
            x[i] = (b[i] - summation) / A[i][i]

        if np.linalg.norm(x - XO, ord=np.inf) < TOL:
            print(f"Converged in {k} iterations:")
            return x.reshape(-1, 1)

        k += 1
        XO = x.copy()
        print(XO) #print this after each iteration

    print("Maximum number of iterations exceeded")
    return x.reshape(-1, 1)


def GaussSeidel(A, b_T, XO_T, TOL, N):
    k = 1
    n = len(A)

    # Flatten inputs into 1D arrays so indexing works cleanly
    XO = XO_T.flatten().astype(float)
    b = b_T.flatten().astype(float)
    x = np.zeros(n, dtype=float)

    while k <= N:
        for i in range(n):
            summation = sum(A[i][j] * x[j] for j in range(i)) + sum(
                A[i][j] * XO[j] for j in range(i + 1, n)
            )
            x[i] = (b[i] - summation) / A[i][i]

        if np.linalg.norm(x - XO, ord=np.inf) < TOL:
            print(f"Converged in {k} iterations:")
            return x.reshape(-1, 1)

        k += 1
        XO = x.copy()
        print(XO) #print this after each iteration

    print("Maximum number of iterations exceeded")
    return x.reshape(-1, 1)


# 1. Fixed stray quotes around -1 and -2
A = np.array(
    [[-2,1,0.5],[1,-2,-0.5],[0,1,2]],
    dtype=float,
)

b = np.array([[4],[-4],[0]], dtype=float)

x0 = np.zeros((len(A), 1))

TOL = 0.0000067
N = 67

print(GaussSeidel(A, b, x0, TOL, N))
