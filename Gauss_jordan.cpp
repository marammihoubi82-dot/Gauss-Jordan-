#include <iostream>
#include <cmath>
using namespace std;

#define MAX 10   // maximum allowed size for equations

void gaussJordan(double A[MAX][MAX], double B[MAX], int N) {
    for (int k = 0; k < N; k++) {

        // --- Partial Pivoting ---
        if (fabs(A[k][k]) < 1e-9)// Because = means assignment not comparison and directly comparing a floating point number to 0 is inaccurate due to possible rounding errors
 {
            for (int i = k + 1; i < N; i++) {
                if (fabs(A[i][k]) > fabs(A[k][k])) {
                    // Swap rows in A
                    for (int j = 0; j < N; j++) {
                        double temp = A[k][j];
                        A[k][j] = A[i][j];
                        A[i][j] = temp;
                    }
                    // Swap values in B
                    double tempB = B[k];
                    B[k] = B[i];
                    B[i] = tempB;
                    break;
                }
            }
        }

        // --- Check for zero pivot ---
        if (fabs(A[k][k]) < 1e-9) {
            cerr << "Error: Singular matrix (zero pivot detected)." << endl;
            return;
        }

        // --- Division of pivot row ---
        double pivot = A[k][k];
        for (int j = 0; j < N; j++) {
            A[k][j] /= pivot;
        }
        B[k] /= pivot;

        // --- Elimination loop ---
        for (int i = 0; i < N; i++) {
            if (i == k) continue;
            double factor = A[i][k];
            for (int j = 0; j < N; j++) {
                A[i][j] -= factor * A[k][j];
            }
            B[i] -= factor * B[k];
        }
    }
}

int main() {
    int N;
    double A[MAX][MAX];
    double B[MAX];
    //Input number of equations
    cout << "Enter the number of equations (N <= " << MAX << "): ";
    cin >> N;

    if (N > MAX || N <= 0) {
        cerr << "Error: N must be between 1 and " << MAX << endl;
        return 1;
    }
  //Input matrix A
    cout << "Enter the coefficients of matrix A (" << N << "x" << N << "):\n";
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            cout << "A[" << i + 1 << "][" << j + 1 << "] = ";
            cin >> A[i][j];
        }
    }
  //Input vector B
    cout << "\nEnter the constants vector B (" << N << " values):\n";
    for (int i = 0; i < N; i++) {
        cout << "B[" << i + 1 << "] = ";
        cin >> B[i];
    }

    // Perform Gauss-Jordan elimination
    gaussJordan(A, B, N);

    // --- Print the transformed matrix ---
    cout << "\nThe transformed matrix (A):" << endl;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            cout << A[i][j] << "\t";
        }
        cout << endl;
    }

    // --- Print the results ---
    cout << "\nThe solution (X):" << endl;
    for (int i = 0; i < N; i++) {
        cout << "x" << i + 1 << " = " << B[i] << endl;
    }

    return 0;
}
