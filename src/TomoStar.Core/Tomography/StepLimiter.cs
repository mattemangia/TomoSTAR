// Copyright 2026 Matteo Mangiagalli
// SPDX-License-Identifier: Apache-2.0

namespace TomoStar.Core.Tomography;

/// <summary>
/// Step-length control of a Gauss-Newton update: how far the velocity columns may move in one iteration.
/// </summary>
/// <remarks>
/// Scaling the whole update by its single largest velocity change lets a handful of cells that the data
/// barely constrain (the top cell under a station, a corner of the grid) shorten the step of every other
/// cell: on real local-earthquake data the step fell to 7 % at every iteration, the model and the
/// hypocentres stopped far from convergence and synthetic checkerboards came back with a small fraction
/// of their amplitude. The scale is therefore taken from a high quantile of the changes
/// (<see cref="TomographySettings.StepLimitQuantile"/>, 0.99 by default), so it follows the bulk of the
/// model, and the few columns still beyond <see cref="TomographySettings.MaxSlownessStep"/> are clipped one
/// by one. With quantile 1 nothing is clipped and the whole update is scaled by the largest change, as
/// before.
/// </remarks>
internal static class StepLimiter
{
    /// <summary>
    /// The step to apply, its scale and the number of velocity columns clipped. <paramref name="blocks"/> are the
    /// velocity column blocks (offset, count); hypocentre and station columns are scaled with them but never clipped.
    /// </summary>
    public static (double[] Step, double Scale, int Clipped) Limit(double[] x, IReadOnlyList<(int Offset, int Count)> blocks,
        double maxStep, double quantile)
    {
        if (maxStep <= 0) return (x, 1, 0);
        var mags = new List<double>();
        foreach (var (off, count) in blocks)
            for (var c = 0; c < count; c++) mags.Add(Math.Abs(x[off + c]));
        if (mags.Count == 0) return (x, 1, 0);
        var q = Math.Clamp(double.IsFinite(quantile) && quantile > 0 ? quantile : 1, 0.5, 1);
        double reference;
        if (q >= 1) reference = mags.Max();
        else
        {
            var nonZero = mags.Where(m => m > 0).OrderBy(m => m).ToArray();
            reference = nonZero.Length == 0 ? 0 : nonZero[Math.Min(nonZero.Length - 1, (int)Math.Floor(q * nonZero.Length))];
        }
        var f = reference > maxStep ? maxStep / reference : 1;
        var step = f < 1 ? x.Select(v => v * f).ToArray() : (double[])x.Clone();
        var clipped = 0;
        foreach (var (off, count) in blocks)
            for (var c = off; c < off + count; c++)
                if (Math.Abs(step[c]) > maxStep)
                {
                    step[c] = Math.CopySign(maxStep, step[c]);
                    clipped++;
                }
        return (step, f, clipped);
    }
}
