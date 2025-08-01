import org.json.JSONObject;
import org.json.JSONTokener;

import java.io.FileInputStream;
import java.io.InputStream;
import java.util.*;

public class PolynomialSolver {
    static class Point {
        int x, y;

        Point(int x, int y) {
            this.x = x;
            this.y = y;
        }
    }

    public static void main(String[] args) throws Exception {

        String fileName = args.length > 0 ? args[0] : "input.json";
        InputStream is = new FileInputStream(fileName);
        JSONObject obj = new JSONObject(new JSONTokener(is));

        List<Point> points = new ArrayList<>();
        for (String key : obj.keySet()) {
            if (key.equals("keys"))
                continue;

            int x = Integer.parseInt(key);
            JSONObject pointObj = obj.getJSONObject(key);
            int base = Integer.parseInt(pointObj.getString("base"));
            String value = pointObj.getString("value");

            // FIX: use BigInteger for decoding large values
            int y = new java.math.BigInteger(value, base).intValue();

            points.add(new Point(x, y));
        }

        int k = obj.getJSONObject("keys").getInt("k");
        if (points.size() < k) {
            throw new IllegalArgumentException("Not enough points to solve polynomial of degree " + (k - 1));
        }

        // Build matrices A and B for Ax = B
        double[][] A = new double[k][k];
        double[] B = new double[k];

        for (int i = 0; i < k; i++) {
            Point pt = points.get(i);
            B[i] = pt.y;
            for (int j = 0; j < k; j++) {
                A[i][j] = Math.pow(pt.x, k - j - 1); // descending powers of x
            }
        }

        // Solve for coefficients
        double[] coeffs = solveSystem(A, B);

        // Print decoded points
        System.out.println(" Decoded Points:");
        for (Point pt : points) {
            System.out.printf("(%d, %d)\n", pt.x, pt.y);
        }

        // Print final polynomial
        System.out.print("\n Polynomial: f(x) = ");
        for (int i = 0; i < coeffs.length; i++) {
            int power = coeffs.length - i - 1;
            System.out.printf("%.2fx^%d", coeffs[i], power);
            if (i != coeffs.length - 1)
                System.out.print(" + ");
        }

        // Print the constant term (secret)
        System.out.printf("\n Secret (c) = %.2f\n", coeffs[coeffs.length - 1]);
    }

    // Solves any n x n linear system using Gauss-Jordan Elimination
    static double[] solveSystem(double[][] A, double[] B) {
        int n = B.length;
        double[][] augmented = new double[n][n + 1];

        // Build augmented matrix [A | B]
        for (int i = 0; i < n; i++) {
            System.arraycopy(A[i], 0, augmented[i], 0, n);
            augmented[i][n] = B[i];
        }

        // Gauss-Jordan elimination
        for (int i = 0; i < n; i++) {
            // Find pivot
            int maxRow = i;
            for (int k = i + 1; k < n; k++) {
                if (Math.abs(augmented[k][i]) > Math.abs(augmented[maxRow][i])) {
                    maxRow = k;
                }
            }

            // Swap rows
            double[] temp = augmented[i];
            augmented[i] = augmented[maxRow];
            augmented[maxRow] = temp;

            // Check for singular matrix
            if (Math.abs(augmented[i][i]) < 1e-10) {
                throw new ArithmeticException("Matrix is singular or nearly singular.");
            }

            // Normalize pivot row
            double pivot = augmented[i][i];
            for (int j = 0; j <= n; j++) {
                augmented[i][j] /= pivot;
            }

            // Eliminate all other rows
            for (int k = 0; k < n; k++) {
                if (k == i)
                    continue;
                double factor = augmented[k][i];
                for (int j = 0; j <= n; j++) {
                    augmented[k][j] -= factor * augmented[i][j];
                }
            }
        }

        // Extract solution
        double[] result = new double[n];
        for (int i = 0; i < n; i++) {
            result[i] = augmented[i][n];
        }
        return result;
    }
}
