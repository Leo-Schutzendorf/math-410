import numpy as np


def SOR(A, b, w, TOL, N, old_x):
    k = 1
    n = len(A)
    XO = np.array(old_x, dtype=float)
    x = XO.copy()

    while k <= N:
        for i in range(n):
            coef = w / A[i][i]
            # Fixed range(i) to include up to i-1, and range(i+1, n) for old values
            sum_new = sum(A[i][j] * x[j] for j in range(i))
            sum_old = sum(A[i][j] * XO[j] for j in range(i + 1, n))

            # Included the (1 - w) * XO[i] term and assigned to x[i]
            x[i] = (1 - w) * XO[i] + coef * (b[i] - sum_new - sum_old)

        if np.linalg.norm(x - XO, ord=np.inf) < TOL:
            print(f"Converged in {k} iterations:")
            return x

        k += 1
        XO = x.copy()  # Use .copy() so XO and x don't overwrite each other

    print("Maximum number of iterations exceeded.")
    return x

A = np.zeros((80, 80))
for i in range(len(A)):
    idx = i + 1  # Use 1-based index for math formula to avoid zero row
    for j in range(len(A)):
        if j == i:
            A[i, j] = 2 * idx
        elif j == i + 2 or j == i - 2:
            A[i, j] = idx / 2
        elif j == i + 4 or j == i - 4:
            A[i, j] = idx / 4

b = np.pi * np.ones(80)
x0 = np.zeros(80)  # Changed to 1D array to match b
TOL = 0.00001
N = 300
w = 1.1

answer = SOR(A, b, w, TOL, N, x0)

for element in answer:
    print(str(np.pi/element)+"skibidi")