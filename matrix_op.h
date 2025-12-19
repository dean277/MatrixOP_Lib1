#ifndef MATRIX_OP_H
#define MATRIX_OP_H

#define SIZE 3

/* Basic operations */
void mat_add(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]);
void mat_sub(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]);
void mat_elem_mul(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]);

/* Linear operations */
void mat_mul(const double A[SIZE][SIZE], const double B[SIZE][SIZE], double R[SIZE][SIZE]);
void mat_transpose(const double A[SIZE][SIZE], double R[SIZE][SIZE]);

/* Advanced operations */
double mat_det(const double A[SIZE][SIZE]);
void mat_adjoint(const double A[SIZE][SIZE], double R[SIZE][SIZE]);

/* Inverse (return 1 if success, 0 if singular) */
int mat_inverse(const double A[SIZE][SIZE], double R[SIZE][SIZE]);

#endif

