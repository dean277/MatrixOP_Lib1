#include <stdio.h>
#include "matrix_op.h"
//oiujy

static void print_mat(const char *title, const double M[SIZE][SIZE]) {
	int r,c;
    printf("%s\n", title);
    for (r = 0; r < SIZE; r++) {
        for (c = 0; c < SIZE; c++) {
            printf("%10.4f ", M[r][c]);
        }
        printf("\n");
    }
    printf("\n");
}

int main(void) {
    double A[SIZE][SIZE] = {
        { 1,  2,  3},
        { 0,  1,  4},
        { 5,  6,  0}
    };

    double B[SIZE][SIZE] = {
        { -2,  1,  0},
        {  3,  0,  1},
        {  4, -1,  2}
    };

    double R[SIZE][SIZE];

    print_mat("A =", A);
    print_mat("B =", B);

    mat_add(A, B, R);
    print_mat("A + B =", R);

    mat_sub(A, B, R);
    print_mat("A - B =", R);

    mat_elem_mul(A, B, R);
    print_mat("A o B (element-wise) =", R);

    mat_mul(A, B, R);
    print_mat("A * B =", R);

    mat_transpose(A, R);
    print_mat("A^T =", R);

    double detA = mat_det(A);
    printf("det(A) = %.6f\n\n", detA);

    mat_adjoint(A, R);
    print_mat("adj(A) =", R);

    if (mat_inverse(A, R)) {
        print_mat("A^{-1} =", R);

        double Icheck[SIZE][SIZE];
        mat_mul(A, R, Icheck);
        print_mat("A * A^{-1} (should be close to I) =", Icheck);
    } else {
        printf("A is singular, inverse does not exist.\n");
    }

    return 0;
}

