using System;

namespace SLAU_Solver
{
    class Program
    {
        static void Main()
        {
            Console.WriteLine("=== ЗАДАНИЕ 3: РЕШЕНИЕ СЛАУ ===\n");

            // Пример для Гаусса
            Console.WriteLine("1. МЕТОД ГАУССА");
            double[,] A1 = { { 2, 1 }, { 1, 3 } };
            double[] b1 = { 5, 5 };
            double[] x1 = Gauss(A1, b1);
            PrintSolution("Гаусса", x1, A1, b1);

            // Пример для Холецкого
            Console.WriteLine("\n2. МЕТОД ХОЛЕЦКОГО");
            double[,] A2 = { { 4, 2, 2 }, { 2, 2, 1 }, { 2, 1, 3 } };
            double[] b2 = { 1, 2, 3 };
            double[] x2 = Cholesky(A2, b2);
            PrintSolution("Холецкого", x2, A2, b2);
            Console.ReadKey();
        }

        static double[] Gauss(double[,] A, double[] b)
        {
            int n = b.Length;
            double[,] M = new double[n, n + 1];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++) M[i, j] = A[i, j];
                M[i, n] = b[i];
            }

            // Прямой ход
            for (int i = 0; i < n; i++)
            {
                for (int j = i + 1; j < n; j++)
                {
                    double m = M[j, i] / M[i, i];
                    for (int k = i; k <= n; k++)
                        M[j, k] -= m * M[i, k];
                }
            }

            // Обратный ход
            double[] x = new double[n];
            for (int i = n - 1; i >= 0; i--)
            {
                double sum = 0;
                for (int j = i + 1; j < n; j++) sum += M[i, j] * x[j];
                x[i] = (M[i, n] - sum) / M[i, i];
            }
            return x;
        }

        static double[] Cholesky(double[,] A, double[] b)
        {
            int n = b.Length;
            double[,] L = new double[n, n];

            // Разложение A = L*L^T
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j <= i; j++)
                {
                    double sum = 0;
                    for (int k = 0; k < j; k++) sum += L[i, k] * L[j, k];

                    if (i == j) L[i, i] = Math.Sqrt(A[i, i] - sum);
                    else L[i, j] = (A[i, j] - sum) / L[j, j];
                }
            }

            // Решение L*y = b
            double[] y = new double[n];
            for (int i = 0; i < n; i++)
            {
                double sum = 0;
                for (int j = 0; j < i; j++) sum += L[i, j] * y[j];
                y[i] = (b[i] - sum) / L[i, i];
            }

            // Решение L^T*x = y
            double[] x = new double[n];
            for (int i = n - 1; i >= 0; i--)
            {
                double sum = 0;
                for (int j = i + 1; j < n; j++) sum += L[j, i] * x[j];
                x[i] = (y[i] - sum) / L[i, i];
            }
            return x;
        }

        static void PrintSolution(string method, double[] x, double[,] A, double[] b)
        {
            Console.WriteLine($"Решение методом {method}:");
            for (int i = 0; i < x.Length; i++)
                Console.WriteLine($"  x[{i + 1}] = {x[i]:F6}");

            // Невязка
            Console.WriteLine("Невязка r = A*x - b:");
            for (int i = 0; i < b.Length; i++)
            {
                double sum = 0;
                for (int j = 0; j < x.Length; j++) sum += A[i, j] * x[j];
                double r = sum - b[i];
                Console.WriteLine($"  r[{i + 1}] = {r:E6}");
               
            }
        }
    }
}