import java.math.BigInteger;

public class java {

    public static void main(String[] args) {
        BigInteger[] roots = {
            BigInteger.valueOf(1),
            BigInteger.valueOf(2),
            BigInteger.valueOf(3)
        };

        int k = roots.length;
        int m = k;

        m = k - 1;

        System.out.println("Solving polynomial degree m = " + m + " with k = " + k + " roots");

        double[] coefficients = solvePolynomialCoefficients(roots, m);

        System.out.println("Polynomial coefficients (a_0 to a_" + (m - 1) + "):");
        for (int i = 0; i < coefficients.length; i++) {
            System.out.printf("a_%d = %.6f\n", i, coefficients[i]);
        }
        System.out.println("a_" + m + " = 1.0 (leading coefficient fixed)");
    }
    public static double[] solvePolynomialCoefficients(BigInteger[] roots, int m) {
        if (roots.length < m) {
            throw new IllegalArgumentException("Not enough roots to solve polynomial of degree " + m);
        }

        double[][] V = new double[m][m];
        double[] b = new double[m];

        for (int i = 0; i < m; i++) {
            double r = roots[i].doubleValue();
            double power = 1.0;
            for (int j = 0; j < m; j++) {
                V[i][j] = power;
                power *= r;
            }
            b[i] = -Math.pow(r, m);
        }

        return gaussianElimination(V, b);
    }
    public static double[] gaussianElimination(double[][] A, double[] b) {
        int n = b.length;

        for (int p = 0; p < n; p++) {
            int max = p;
            for (int i = p + 1; i < n; i++) {
                if (Math.abs(A[i][p]) > Math.abs(A[max][p])) {
                    max = i;
                }
            }
            double[] temp = A[p];
            A[p] = A[max];
            A[max] = temp;
            double t = b[p];
            b[p] = b[max];
            b[max] = t;
            if (Math.abs(A[p][p]) < 1e-15) {
                throw new ArithmeticException("Matrix is singular or nearly singular");
            }
            for (int i = p + 1; i < n; i++) {
                double alpha = A[i][p] / A[p][p];
                b[i] -= alpha * b[p];
                for (int j = p; j < n; j++) {
                    A[i][j] -= alpha * A[p][j];
                }
            }
        }
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double sum = 0.0;
            for (int j = i + 1; j < n; j++) {
                sum += A[i][j] * x[j];
            }
            x[i] = (b[i] - sum) / A[i][i];
        }

        return x;
    }
}
