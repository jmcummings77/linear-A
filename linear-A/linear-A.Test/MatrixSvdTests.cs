using System;
using NUnit.Framework;

namespace linear_A.Test;

public class MatrixSvdTests
{
    [Test]
    public void EconomyFactorsOwnStorageAndRejectInvalidOptions()
    {
        var a = new Matrix<double>(new double[,] { { 3, 0, 0 }, { 0, 4, 0 } });
        var result = a.Svd();
        Assert.That(result.Values, Is.EqualTo(new[] { 4.0, 3.0 }));
        Assert.That(result.U.RowCount, Is.EqualTo(2));
        Assert.That(result.Vt.ColumnCount, Is.EqualTo(3));
        result.U[0, 0] = 99; result.Values[0] = 99;
        Assert.That(a[0, 0], Is.EqualTo(3));
        Assert.Throws<ArgumentOutOfRangeException>(() => a.Svd(tolerance: double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => a.Svd(maxSweeps: 0));
        a[0, 0] = double.PositiveInfinity;
        Assert.Throws<ArgumentException>(() => a.Svd());
    }

    [Test]
    public void MixedScalesPreserveSmallSingularVectorAndSolves()
    {
        // Scaling by the largest entry alone rounds t / 2^1023 to a subnormal.
        double t = Math.ScaleB(1.25, -51);
        var a = new Matrix<double>(new double[,] { { Math.ScaleB(1, 1023), 0 }, { 0, t }, { 0, t } });
        var b = new Matrix<double>(new double[,] { { 0 }, { t }, { t } });
        var result = a.Svd();

        Assert.That(result.Values[1] / t, Is.EqualTo(Math.Sqrt(2)).Within(1e-14));
        Assert.That(double.Hypot(result.U[1, 1], result.U[2, 1]), Is.EqualTo(1).Within(1e-14));
        Assert.That(a.SolveMinimumNorm(b, relativeCutoff: 0)[1, 0], Is.EqualTo(1).Within(1e-14));
        // The penalty equals the squared norm of the second column, halving its coefficient.
        Assert.That(a.SolveRidge(b, 2 * t * t)[1, 0], Is.EqualTo(0.5).Within(1e-14));
    }

    [Test]
    public void ExhaustedIterationsFailExplicitly()
    {
        var a = new Matrix<double>(new double[,] { { 1, 2, 3 }, { 4, 5, 7 }, { 6, 8, 9 } });
        Assert.Throws<ArithmeticException>(() => a.Svd(maxSweeps: 1));
        Assert.That(a.Svd().Values.Length, Is.EqualTo(3));
    }
}
