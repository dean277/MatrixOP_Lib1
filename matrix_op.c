#include "matrix_op.h"

/* 2x2 determinant helper */
static double det2(double a, double b, double c, double d) {
    return a * d - b * c;
}

void mat_add(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]) {
    int r,c;
	for (r = 0; r < SIZE; r++)
        for (c = 0; c < SIZE; c++)
            R[r][c] = A[r][c] + B[r][c];
}

void mat_sub(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]) {
    int r,c;
	for (r = 0; r < SIZE; r++)
        for (c = 0; c < SIZE; c++)
            R[r][c] = A[r][c] - B[r][c];
}

void mat_elem_mul(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]) {
    int r,c;
	for (r = 0; r < SIZE; r++)
        for (c = 0; c < SIZE; c++)
            R[r][c] = A[r][c] * B[r][c];
}

void mat_mul(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]) {
    int r,c,k;
	for (r = 0; r < SIZE; r++) {
        for (c = 0; c < SIZE; c++) {
            double sum = 0.0;
            for (k = 0; k < SIZE; k++) {
                sum += A[r][k] * B[k][c];
            }
            R[r][c] = sum;
        }
    }
}

void mat_transpose(const double A[SIZE][SIZE], double R[SIZE][SIZE]) {
    int r,c;
	for (r = 0; r < SIZE; r++)
        for (c = 0; c < SIZE; c++)
            R[c][r] = A[r][c];
}

/* 3x3 determinant (Sarrus / cofactor expansion) */
double mat_det(const double A[SIZE][SIZE]) {
    double a = A[0][0], b = A[0][1], c = A[0][2];
    double d = A[1][0], e = A[1][1], f = A[1][2];
    double g = A[2][0], h = A[2][1], i = A[2][2];

    return a * det2(e, f, h, i)
         - b * det2(d, f, g, i)
         + c * det2(d, e, g, h);
}

/* Adjoint matrix: adj(A) = (cofactor matrix of A)^T */
void mat_adjoint(const double A[SIZE][SIZE], double R[SIZE][SIZE]) {
    double a = A[0][0], b = A[0][1], c = A[0][2];
    double d = A[1][0], e = A[1][1], f = A[1][2];
    double g = A[2][0], h = A[2][1], i = A[2][2];

    /* Cofactor matrix C (not transposed yet) */
    double C00 =  det2(e, f, h, i);
    double C01 = -det2(d, f, g, i);
    double C02 =  det2(d, e, g, h);

    double C10 = -det2(b, c, h, i);
    double C11 =  det2(a, c, g, i);
    double C12 = -det2(a, b, g, h);

    double C20 =  det2(b, c, e, f);
    double C21 = -det2(a, c, d, f);
    double C22 =  det2(a, b, d, e);

    /* adj(A) = C^T */
    R[0][0] = C00; R[0][1] = C10; R[0][2] = C20;
    R[1][0] = C01; R[1][1] = C11; R[1][2] = C21;
    R[2][0] = C02; R[2][1] = C12; R[2][2] = C22;
}

/* Inverse: A^{-1} = (1/det(A)) * adj(A) */
int mat_inverse(const double A[SIZE][SIZE], double R[SIZE][SIZE]) {
	int r,c;
    const double det = mat_det(A);

    /* 避免浮點誤差：det 很接近 0 也視為不可逆 */
    const double eps = 1e-12;
    if (det > -eps && det < eps) return 0;

    double adj[SIZE][SIZE];
    mat_adjoint(A, adj);

    for (r = 0; r < SIZE; r++)
        for (c = 0; c < SIZE; c++)
            R[r][c] = adj[r][c] / det;

    return 1;
}

