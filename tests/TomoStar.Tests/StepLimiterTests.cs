// Copyright 2026 Matteo Mangiagalli
// SPDX-License-Identifier: Apache-2.0

using TomoStar.Core.Tomography;

namespace TomoStar.Tests;

public class StepLimiterTests
{
    // 2000 velocity columns moving 5 %, three unconstrained ones asking for 200 %, then hypocentre columns.
    private static double[] Update()
    {
        var x = new double[2010];
        for (var i = 0; i < 2000; i++) x[i] = i % 2 == 0 ? 0.05 : -0.05;
        x[10] = 2; x[500] = -2; x[1500] = 2;
        for (var i = 2000; i < 2010; i++) x[i] = 0.3;
        return x;
    }

    [Fact]
    public void FewOutliersAreClippedInsteadOfShorteningTheWholeStep()
    {
        var (step, scale, clipped) = StepLimiter.Limit(Update(), [(0, 2000)], 0.1, 0.99);
        Assert.Equal(1, scale);
        Assert.Equal(3, clipped);
        Assert.Equal(0.1, step[10], 12);
        Assert.Equal(-0.1, step[500], 12);
        Assert.Equal(0.05, step[0], 12);
        Assert.Equal(0.3, step[2005], 12); // hypocentre columns are not clipped
    }

    [Fact]
    public void QuantileOneKeepsTheFormerWholeStepScaling()
    {
        var (step, scale, clipped) = StepLimiter.Limit(Update(), [(0, 2000)], 0.1, 1);
        Assert.Equal(0.05, scale, 12);
        Assert.Equal(0, clipped);
        Assert.Equal(0.0025, step[0], 12);
        Assert.Equal(0.015, step[2005], 12);
    }

    [Fact]
    public void BroadLargeUpdateIsScaledAndKeepsItsDirection()
    {
        var x = Enumerable.Range(0, 1000).Select(i => 0.4 * Math.Sin(i)).ToArray();
        var (step, scale, _) = StepLimiter.Limit(x, [(0, 1000)], 0.1, 0.99);
        Assert.True(scale < 0.3);
        Assert.All(step, v => Assert.True(Math.Abs(v) <= 0.1 + 1e-12));
        Assert.Equal(x[7] * scale, step[7], 12);
    }

    [Fact]
    public void DisabledLimitReturnsTheUpdate()
    {
        var x = Update();
        var (step, scale, clipped) = StepLimiter.Limit(x, [(0, 2000)], 0, 0.99);
        Assert.Same(x, step);
        Assert.Equal(1, scale);
        Assert.Equal(0, clipped);
    }
}
