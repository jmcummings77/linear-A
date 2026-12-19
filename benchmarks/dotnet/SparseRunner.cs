using System.Diagnostics;
using System.Globalization;
using System.Text.Json;
using linear_A;
internal static class SparseRunner
{
    internal static void Run(string[] args)
    {
        if (args.Length != (args.Length > 1 && args[1] == "gmres" ? 12 : 11)) throw new ArgumentException("Invalid sparse protocol.");
        var op = args[1]; int Int(int i) => int.Parse(args[i], CultureInfo.InvariantCulture); double Number(int i) => double.Parse(args[i], CultureInfo.InvariantCulture);
        var rows = Int(2); var cols = Int(3); var nnz = Int(4); var iterations = Int(5); var rtol = Number(6); var atol = Number(7); var limit = Int(8); var jacobi = Int(9); var capture = Int(10);
        if (op is not ("mg_setup" or "mg_matrix" or "mg_apply" or "spmv" or "dense" or "cg" or "gmres" or "ic0_factor" or "ic0_apply" or "ilu_setup" or "ilu_apply" or "rcm" or "amd" or "permute" or "permutation_check" or "rcm_solve" or "ilu_solve" or "chol_symbolic" or "chol_factor" or "chol_solve" or "chol_total" or "chol_rcm_total" or "chol_amd_total") || rows < 0 || cols < 0 || nnz < 0 || iterations < 0 || (jacobi < 0 || jacobi > (op == "cg" ? 5 : op == "gmres" ? 3 : 1)) || capture is < 0 or > 1) throw new ArgumentException("Invalid sparse options.");
        var tokens = Console.In.ReadToEnd().Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries); var count = op is "cg" or "gmres" ? rows : cols;
        if (tokens.Length != checked(rows + 1 + 2 * nnz + count)) throw new ArgumentException("Incorrect sparse input count.");
        var offset = 0; int[] Indices(int n) => Enumerable.Range(0, n).Select(_ => int.Parse(tokens[offset++], CultureInfo.InvariantCulture)).ToArray(); double[] Values(int n) => Enumerable.Range(0, n).Select(_ => double.Parse(tokens[offset++], CultureInfo.InvariantCulture)).ToArray();
        var rp = Indices(rows + 1); var ci = Indices(nnz); var v = Values(nnz); var b = Values(count); var a = new CSRMatrix(rows, cols, rp, ci, v);
        GeometricMultigrid NewMG() { var w = (int)Math.Sqrt(rows); if (rows != cols || w * w != rows) throw new ArgumentException("Multigrid requires a square grid."); return new GeometricMultigrid(w); }
        var mg = op is "mg_apply" or "mg_matrix" || (op == "cg" && jacobi == 4) ? NewMG() : null;
        var factor = op == "ilu_apply" || (op == "gmres" && jacobi == 2) ? new ILU0(a) : null;
        var ic = op == "ic0_apply" || (op == "cg" && jacobi == 2) ? new IC0(a) : null;
        var plan = op is "chol_factor" or "chol_solve" ? new SparseCholeskySymbolic(a) : null;
        var chol = op == "chol_solve" ? plan!.Factorize(a) : null;
        Matrix<double>? dense = null, right = null;
        if (op == "dense") { dense = new Matrix<double>(rows, cols); for (var i = 0; i < rows; i++) for (var p = rp[i]; p < rp[i + 1]; p++) dense[i, ci[p]] = v[p]; right = new Matrix<double>(cols, 1); for (var i = 0; i < cols; i++) right[i, 0] = b[i]; }
        double[] Compute()
        {
            if (op == "mg_setup") { var m = NewMG(); return new double[] { m.Size, m.Levels }; }
            if (op == "mg_matrix") { var m = mg!.Matrix; return m.RowOffsets.Concat(m.ColumnIndices).Select(x => (double)x).Concat(m.Values).ToArray(); }
            if (op == "mg_apply") return mg!.Apply(b);
            if (op == "ic0_factor") { var l = new IC0(a).Lower; return l.RowOffsets.Concat(l.ColumnIndices).Select(x => (double)x).Concat(l.Values).ToArray(); }
            if (op == "ic0_apply") return ic!.Apply(b);
            if (op == "chol_symbolic") { var s = new SparseCholeskySymbolic(a); return s.RowOffsets.Concat(s.ColumnIndices).Concat(s.FillSteps).Select(x => (double)x).ToArray(); }
            if (op == "chol_factor") { var l = plan!.Factorize(a).Lower; return l.RowOffsets.Concat(l.ColumnIndices).Select(x => (double)x).Concat(l.Values).ToArray(); }
            if (op == "chol_solve") return chol!.Solve(b);
            if (op is "chol_total" or "chol_rcm_total" or "chol_amd_total") { var p = op == "chol_amd_total" ? a.ApproximateMinimumDegree() : op == "chol_rcm_total" ? a.ReverseCuthillMcKee() : null; var q = p is null ? a : a.PermuteSymmetric(p); var x = new SparseCholeskySymbolic(q).Factorize(q).Solve(p is null ? b : CSRMatrix.PermuteVector(p, b)); return p is null ? x : CSRMatrix.PermuteVector(p, x, true); }
            if (op is "rcm_solve" or "ilu_solve" or "chol_symbolic" or "chol_factor" or "chol_solve" or "chol_total" or "chol_rcm_total" or "chol_amd_total")
            {
                var p = op == "rcm_solve" ? a.ReverseCuthillMcKee() : Enumerable.Range(0, rows).ToArray(); var q = op == "rcm_solve" ? a.PermuteSymmetric(p) : a; var rhs = op == "rcm_solve" ? CSRMatrix.PermuteVector(p, b) : b;
                var orderedResult = q.Gmres(rhs, 20, rtol, atol, limit, false, false, new ILU0(q)); if (!orderedResult.Converged) throw new ArithmeticException("Ordering solve failed: " + orderedResult.Reason); var x = op == "rcm_solve" ? CSRMatrix.PermuteVector(p, orderedResult.X, true) : orderedResult.X; return new double[] { orderedResult.Iterations }.Concat(x).ToArray();
            }
            if (op == "amd") return a.ApproximateMinimumDegree().Select(i => (double)i).ToArray();
            if (op == "rcm") return a.ReverseCuthillMcKee().Select(i => (double)i).ToArray();
            if (op is "permute" or "permutation_check")
            {
                if (b.Any(x => !double.IsFinite(x) || x < 0 || x >= rows || x != Math.Floor(x))) throw new ArgumentException("Invalid permutation.");
                var p = b.Select(x => (int)x).ToArray(); var q = a.PermuteSymmetric(p);
                if (op == "permute") return q.RowOffsets.Select(x => (double)x).Concat(q.ColumnIndices.Select(x => (double)x)).Concat(q.Values).ToArray();
                var x = Enumerable.Range(1, rows).Select(i => (double)i).ToArray(); var y = CSRMatrix.PermuteVector(p, x);
                return y.Concat(CSRMatrix.PermuteVector(p, y, true)).Concat(CSRMatrix.PermuteVector(p, q.Matvec(y), true)).ToArray();
            }
            if (op == "ilu_setup") { var f = new ILU0(a); return new double[] { f.Size, f.NNZ }; }
            if (op == "ilu_apply") return factor!.Apply(b);
            if (op == "spmv") return a.Matvec(b);
            if (op == "dense") { var value = dense! * right!; return Enumerable.Range(0, rows).Select(i => value[i, 0]).ToArray(); }
            if (op == "gmres")
            {
                var g = a.Gmres(b, Int(11), rtol, atol, limit, jacobi == 1, capture != 0, jacobi == 3 ? new ILU0(a) : factor);
                if (iterations > 0) { if (!g.Converged) throw new ArithmeticException("Benchmark GMRES did not converge: " + g.Reason); return g.X; }
                var packed = new List<double> { Array.IndexOf(new[] { "converged", "iteration_limit", "breakdown", "nonfinite", "stagnation" }, g.Reason), g.Iterations, g.Residuals.Length };
                packed.AddRange(g.X); packed.AddRange(g.Residuals); packed.AddRange(g.EstimatedResiduals); packed.Add(g.Restarts.Length); packed.AddRange(g.Restarts.Select(v => (double)v)); foreach (var frame in g.Iterates) packed.AddRange(frame); return packed.ToArray();
            }
            var r = a.ConjugateGradient(b, rtol, atol, limit, jacobi == 1, capture != 0, jacobi == 5 ? NewMG() : jacobi == 4 ? mg : jacobi == 3 ? new IC0(a) : ic);
            if (iterations > 0) { if (!r.Converged) throw new ArithmeticException("Benchmark CG did not converge: " + r.Reason); return r.X; }
            var result = new List<double> { Array.IndexOf(new[] { "converged", "iteration_limit", "breakdown", "nonfinite" }, r.Reason), r.Iterations, r.Residuals.Length };
            result.AddRange(r.X); result.AddRange(r.Residuals); foreach (var frame in r.Iterates) result.AddRange(frame); return result.ToArray();
        }
        if (iterations == 0) { var values = Compute(); Console.WriteLine(JsonSerializer.Serialize(new { rows = 1, cols = values.Length, values })); return; }
        for (var i = 0; i < 3; i++) Compute(); var checksum = 0.0; var timer = Stopwatch.StartNew();
        for (var i = 0; i < iterations; i++) foreach (var x in Compute()) checksum += x;
        var elapsed = timer.Elapsed.TotalNanoseconds;
        if (!double.IsFinite(checksum)) throw new ArithmeticException("Nonfinite benchmark checksum.");
        Console.WriteLine(JsonSerializer.Serialize(new { elapsed_ns = elapsed, iterations, checksum }));
    }
}
