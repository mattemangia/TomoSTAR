// Copyright 2026 Matteo Mangiagalli
// SPDX-License-Identifier: Apache-2.0

using TomoStar.Core.Forward;
using TomoStar.Core.Geo;
using TomoStar.Core.Model;

namespace TomoStar.Tests;

public class EikonalSensitivityTests
{
    [Fact]
    public void FastMarchingIsInvariantToALargeOriginTimeOffset()
    {
        var grid = new SphericalGrid(new GridDefinition { MinLon = -.3, MaxLon = .3, MinLat = -.3, MaxLat = .3,
            MinDepthKm = 0, MaxDepthKm = 40, Nx = 15, Ny = 15, Nz = 41 });
        var slow = Enumerable.Range(0, grid.Count).Select(n => 1 / (3.4 + .01 * grid.DepthKm[grid.Decompose(n).K])).ToArray();
        var seeds = SphericalEikonal.PointSource(grid, slow, -.21, -.23, .1);
        var metric = new GridMetric(grid);
        var zero = SphericalEikonal.Solve(metric, slow, seeds);
        var shifted = SphericalEikonal.Solve(metric, slow, seeds.Select(s => new SeedNode(s.Index, s.Time + 10000)).ToArray());
        Assert.True(zero.Zip(shifted, (a, b) => Math.Abs(a - (b - 10000))).Max() < 1e-8);
    }

    [Fact]
    public void HypocentreGradientDifferentiatesTheSameInterpolatedTime()
    {
        var grid = new SphericalGrid(new GridDefinition { MinLon = -.3, MaxLon = .3, MinLat = -.3, MaxLat = .3,
            MinDepthKm = 0, MaxDepthKm = 30, Nx = 7, Ny = 7, Nz = 16 });
        var values = Enumerable.Range(0, grid.Count).Select(n => { var (i, j, k) = grid.Decompose(n); return .1 * i * i + .3 * j * k + .05 * k * k; }).ToArray();
        var path = Path.Combine(Path.GetTempPath(), $"tomostar_position_derivative_{Guid.NewGuid():N}.qttb");
        try
        {
            TravelTimeTable.Write(path, new TravelTimeTableHeader { Grid = grid.Definition }, values);
            using var table = TravelTimeTable.Open(path);
            const double lon = .137, lat = -.123, depth = 13.4, step = .001;
            var derivative = table.InterpolantGradient(lon, lat, depth);
            var radius = GeoMath.EarthRadiusKm - depth;
            var dx = step / (radius * Math.Cos(lat * GeoMath.Deg2Rad) * GeoMath.Deg2Rad);
            var dy = step / (radius * GeoMath.Deg2Rad);
            Assert.Equal((table.Time(lon + dx, lat, depth) - table.Time(lon - dx, lat, depth)) / (2 * step), derivative.DtDe, 8);
            Assert.Equal((table.Time(lon, lat + dy, depth) - table.Time(lon, lat - dy, depth)) / (2 * step), derivative.DtDn, 8);
            Assert.Equal((table.Time(lon, lat, depth + step) - table.Time(lon, lat, depth - step)) / (2 * step), derivative.DtDz, 8);
        }
        finally { File.Delete(path); }
    }

    [Theory]
    [InlineData(false, false, false, false)]
    [InlineData(false, false, true, false)]
    [InlineData(false, true, false, false)]
    [InlineData(false, true, true, false)]
    [InlineData(true, false, false, false)]
    [InlineData(true, false, true, false)]
    [InlineData(true, true, false, false)]
    [InlineData(true, true, true, false)]
    [InlineData(true, false, false, true)]
    [InlineData(true, true, false, true)]
    [InlineData(true, false, true, true)]
    [InlineData(true, true, true, true)]
    public void DiscreteDerivativeMatchesCentralDifferences(bool extended, bool insideSourceNeighbourhood, bool sharpJump, bool clampedExtension)
    {
        var inv = new SphericalGrid(new GridDefinition { MinLon = -.4, MaxLon = .4, MinLat = -.4, MaxLat = .4,
            MinDepthKm = 0, MaxDepthKm = 30, Nx = 9, Ny = 9, Nz = 16 });
        var forward = new GridDefinition { MinLon = -.65, MaxLon = .65, MinLat = -.65, MaxLat = .65,
            MinDepthKm = 0, MaxDepthKm = 40, Nx = 27, Ny = 27, Nz = 41 };
        if (!extended) forward = inv.Definition.Refined(2);
        var background = new VelocityModel1D { Nodes = [new VelocityNode(0, 5.8, 3.4), new VelocityNode(50, 6.5, 3.9)] };
        var domain = new ForwardDomain(forward, background, extended && !clampedExtension);
        var vp = Enumerable.Range(0, inv.Count).Select(n => 5.8 + .01 * inv.DepthKm[inv.Decompose(n).K]).ToArray();
        var slow = Enumerable.Range(0, inv.Count).Select(n =>
        {
            var (i, j, k) = inv.Decompose(n); var depth = inv.DepthKm[k];
            return 1 / (3.4 + .008 * depth + (sharpJump && depth >= 16 ? .5 : 0) + .03 * Math.Sin(.7 * i) * Math.Cos(.5 * j));
        }).ToArray();
        var direction = Enumerable.Range(0, inv.Count).Select(n =>
        {
            var (i, j, k) = inv.Decompose(n);
            return .6 + .3 * Math.Sin(i * .6) * Math.Cos(j * .5) * Math.Cos(k * .35);
        }).ToArray();
        double sourceLon = extended ? -.51 : -.31, sourceLat = extended ? -.49 : -.29;
        var receiver = insideSourceNeighbourhood ? (Lon: sourceLon + .025, Lat: sourceLat + .02, Depth: 4.3)
            : (Lon: .31, Lat: .29, Depth: 24.3);
        ushort[] stencil = [];
        double[] Solve(double epsilon, out ForwardModel model)
        {
            model = ForwardModel.FromInversionGrid(inv, vp, slow.Select((s, n) => 1 / (s * (1 + epsilon * direction[n]))).ToArray(), domain);
            var seeds = SphericalEikonal.PointSource(model.Grid, model.SlownessS, sourceLon, sourceLat, .1);
            var solved = SphericalEikonal.SolveWithStencil(model.Metric, model.SlownessS, seeds);
            stencil = solved.Stencil;
            Assert.Equal(SphericalEikonal.Solve(model.Metric, model.SlownessS, seeds), solved.Time);
            return solved.Time;
        }
        var path = Path.Combine(Path.GetTempPath(), $"tomostar_derivative_{Guid.NewGuid():N}.qttb");
        try
        {
            var zero = Solve(0, out var model);
            var header = new TravelTimeTableHeader { Grid = forward, Lon = sourceLon, Lat = sourceLat, DepthKm = .1, Solver = "fast marching (CPU)" };
            TravelTimeTable.Write(path, header, zero, stencil);
            double prediction;
            using (var table = TravelTimeTable.Open(path))
            {
                Assert.True(table.Header.HasEikonalStencil);
                var derivative = new EikonalSensitivity(table, inv, model.SlownessS, slow, domain.Extended && domain.Background != null).Compute(receiver.Lon, receiver.Lat, receiver.Depth);
                prediction = derivative.Sum(p => p.Value * slow[p.Key] * direction[p.Key]);
            }
            const double epsilon = .002;
            TravelTimeTable.Write(path, header, Solve(epsilon, out _));
            double plus;
            using (var table = TravelTimeTable.Open(path)) plus = table.Time(receiver.Lon, receiver.Lat, receiver.Depth);
            TravelTimeTable.Write(path, header, Solve(-epsilon, out _));
            double minus;
            using (var table = TravelTimeTable.Open(path)) minus = table.Time(receiver.Lon, receiver.Lat, receiver.Depth);
            var measured = (plus - minus) / (2 * epsilon);
            Assert.True(Math.Abs(prediction - measured) <= .015 * Math.Max(.1, Math.Abs(measured)),
                $"Derivative predicted {prediction:R}, finite difference {measured:R}");
        }
        finally { File.Delete(path); }
    }
}
