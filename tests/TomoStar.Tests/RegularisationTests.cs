// Copyright 2026 Matteo Mangiagalli
// SPDX-License-Identifier: Apache-2.0

using TomoStar.Core.Forward;
using TomoStar.Core.Geo;
using TomoStar.Core.Model;
using TomoStar.Core.Tomography;

namespace TomoStar.Tests;

/// <summary>Regularisation, L-curve corner, resolution tests and data selection of the velocity tomography.</summary>
public class RegularisationTests
{
    private static readonly GridDefinition Grid = new()
    {
        MinLon = 13.0, MaxLon = 13.6, MinLat = 42.5, MaxLat = 43.0, MinDepthKm = -1, MaxDepthKm = 17, Nx = 25, Ny = 12, Nz = 19
    };

    /// <summary>
    /// A layered upper crust (4.6 km/s to 3 km, 5.9 to 7 km, 6.4 below) cut by a thrust striking N-S
    /// and dipping 30° west through 13.3°E at the surface; the hanging wall (west) is raised by 3 km,
    /// so its units sit over the younger ones of the footwall. Returns the grid and Vp at each node.
    /// </summary>
    internal static (SphericalGrid Grid, double[] Vp, double[] Layered) Thrust()
    {
        var grid = new SphericalGrid(Grid);
        var kx = GeoMath.Deg2Rad * GeoMath.EarthRadiusKm * Math.Cos(42.75 * GeoMath.Deg2Rad);
        static double Layer(double z) => z < 3 ? 4.6 + 0.2 * z : z < 7 ? 5.9 : 6.4;
        var vp = new double[grid.Count];
        var layered = new double[grid.Count];
        for (var n = 0; n < grid.Count; n++)
        {
            var (i, j, k) = grid.Decompose(n);
            var x = (grid.LonDeg[i] - 13.3) * kx;            // km east of the fault trace
            var z = grid.DepthKm[k];
            var hanging = x < -z / Math.Tan(30 * GeoMath.Deg2Rad); // west of the plane dipping 30° W
            vp[n] = Layer(hanging ? z + 3 : z);
            layered[n] = Layer(z);
        }
        return (grid, vp, layered);
    }

    private static ObservationSet Data(SphericalGrid grid, double[] vp)
    {
        var sTrue = vp.Select(v => 1 / v).ToArray();
        var data = new ObservationSet();
        var rnd = new Random(6);
        double G() => Math.Sqrt(-2 * Math.Log(1 - rnd.NextDouble())) * Math.Cos(2 * Math.PI * rnd.NextDouble());
        for (var s = 0; s < 40; s++)
            data.Stations.Add(new StationState { Id = $"XX.S{s:00}", Lon = 13.02 + 0.56 * rnd.NextDouble(), Lat = 42.52 + 0.46 * rnd.NextDouble(), DepthKm = -0.5 });
        for (var e = 0; e < 250; e++)
        {
            var ev = new EventState { Id = $"e{e}", Lon = 13.02 + 0.56 * rnd.NextDouble(), Lat = 42.52 + 0.46 * rnd.NextDouble(), DepthKm = 1 + 14 * rnd.NextDouble(), Fixed = true };
            data.Events.Add(ev);
            for (var s = 0; s < data.Stations.Count; s++)
            {
                var st = data.Stations[s];
                var t = RayTracing.Time(RayTracing.Kernel(grid, RayTracing.Straight(ev.Lon, ev.Lat, ev.DepthKm, st.Lon, st.Lat, st.DepthKm, 0.3)), sTrue);
                data.Arrivals.Add(new Observation { Event = e, Station = s, Phase = Phase.P, Time = t + 0.02 * G(), Sigma = 0.02 });
            }
        }
        return data;
    }

    private static readonly GridDefinition LocalGrid = new()
    {
        MinLon = 13.0, MaxLon = 13.6, MinLat = 42.5, MaxLat = 43.0, MinDepthKm = -1, MaxDepthKm = 23, Nx = 13, Ny = 12, Nz = 9
    };

    /// <summary>
    /// Damping and smoothing relative to the data do not depend on how the data are weighted or how many they are: with
    /// every pick uncertainty three times as large, or with every arrival entered twice, the model is the same (the data
    /// rows and the regularisation rows change by the same factor). With absolute weights the first makes the
    /// regularisation nine times as heavy against the data and the model flatter.
    /// </summary>
    [Fact]
    public void RelativeRegularisationDoesNotDependOnTheWeightOrTheNumberOfData()
    {
        var (grid, vpTrue, layered) = Thrust();
        var data = Data(grid, vpTrue);
        var vs = layered.Select(v => v / 1.75).ToArray();
        double[] Invert(ObservationSet d, RegularisationUnits units, double damping, double smoothing)
        {
            var dir = Path.Combine(Path.GetTempPath(), $"tomostar_{Guid.NewGuid():N}");
            try
            {
                var settings = new TomographySettings
                {
                    RayMethod = RayMethod.Straight, InvertS = false, JointHypocentres = false, Iterations = 2, UseOpenCl = false,
                    RegularisationUnits = units, DampingVelocity = damping, Smoothing = smoothing, OutlierMads = 100, MaxAbsResidualSeconds = 100,
                    LsqrIterations = 2000, LsqrTolerance = 1e-10
                };
                return new TravelTimeTomography(grid, settings, dir).Run(d, layered, vs).Vp;
            }
            finally
            {
                if (Directory.Exists(dir)) Directory.Delete(dir, true);
            }
        }
        ObservationSet Uncertain(double factor)
        {
            var d = data.CloneGeometry();
            foreach (var a in d.Arrivals) a.Sigma *= factor;
            return d;
        }
        var twice = data.CloneGeometry();
        twice.Arrivals.AddRange(data.CloneGeometry().Arrivals);
        static double Largest(double[] a, double[] b) => a.Zip(b, (x, y) => Math.Abs(x - y)).Max();

        var reference = Invert(data.CloneGeometry(), RegularisationUnits.RelativeToData, 0.2, 0.5);
        // The model moved: the test is not comparing two starting models.
        Assert.True(Largest(reference, layered) > 0.2, $"largest change {Largest(reference, layered):0.000} km/s");
        var uncertain = Largest(reference, Invert(Uncertain(3), RegularisationUnits.RelativeToData, 0.2, 0.5));
        var doubled = Largest(reference, Invert(twice, RegularisationUnits.RelativeToData, 0.2, 0.5));
        Assert.True(uncertain < 1e-3, $"uncertainties x 3: largest difference {uncertain:0.00000} km/s");
        Assert.True(doubled < 1e-3, $"arrivals twice: largest difference {doubled:0.00000} km/s");

        var absolute = Largest(Invert(data.CloneGeometry(), RegularisationUnits.Absolute, 2, 20), Invert(Uncertain(3), RegularisationUnits.Absolute, 2, 20));
        Assert.True(absolute > 0.05, $"absolute weights, uncertainties x 3: largest difference {absolute:0.000} km/s");
    }

    /// <summary>The typical column norm is the one where half of the squared sensitivity lies in better sampled columns: the fringe does not move it.</summary>
    [Fact]
    public void TypicalColumnNormFollowsTheSensitivityNotTheFringe()
    {
        // Ten well sampled nodes (norm 3) and a thousand barely touched ones (norm 0.01), some never touched.
        var norms2 = Enumerable.Repeat(9.0, 10).Concat(Enumerable.Repeat(1e-4, 1000)).Concat(Enumerable.Repeat(0.0, 50)).ToArray();
        Assert.Equal(3, Regularization.TypicalColumnNorm(norms2), 9);
        Assert.Equal(1, Regularization.TypicalColumnNorm([0, 0]), 9);
        Assert.Equal(4, Regularization.TypicalColumnNorm([1, 4, 16, 1, 1]), 9);
    }

    /// <summary>
    /// The L-curve preview of the parameter advisor on central Italy (INGV picks of 40 events of the 2016 sequence, catalogue
    /// locations, Carannante et al. 2013, smoothing 20): over dampings 1-500 the misfit grows by 9 % and the model norm falls
    /// 500 times; past damping 100 the misfit stops growing (it tends to that of no model) and the curve turns vertical again.
    /// With each axis stretched to [0, 1] the corner was damping 200 (a prior spread of 0.5 % per node, the model gone);
    /// on the L-curve itself (both log axes alike, only bends towards the origin) it is 10.
    /// </summary>
    [Fact]
    public void CornerIgnoresTheBendWhereTheMisfitStopsGrowing()
    {
        (double D, double R, double M)[] row =
        [
            (1, 77.2203, 4.9710), (2, 77.3111, 3.6040), (5, 77.5808, 2.1008), (10, 78.1023, 1.2309), (20, 78.9973, 0.6636),
            (50, 80.7639, 0.2755), (100, 82.3597, 0.1261), (200, 83.6249, 0.0483), (500, 84.3472, 0.0102)
        ];
        Assert.Equal(10, row[TravelTimeTomography.Corner(row.Select(x => (x.R, x.M)).ToList())].D);
        // A constant factor on either norm (other pick uncertainties, another unit) moves the curve, not its corner.
        Assert.Equal(10, row[TravelTimeTomography.Corner(row.Select(x => (3 * x.R, 0.01 * x.M)).ToList())].D);
    }

    /// <summary>
    /// A fast-marching resolution test removes the tables of the synthetic data before the inversion builds its own, so it
    /// never needs twice the disk of the inversion.
    /// </summary>
    [Fact]
    public void SyntheticTablesAreRemovedBeforeTheInversion()
    {
        var grid = new SphericalGrid(LocalGrid);
        var bg = VelocityModel1D.FromLayers("bg", [(0, 5.8, 3.3)], 30);
        var (vp0, vs0) = TravelTimeTomography.StartingModel(grid, bg);
        var geometry = new ObservationSet();
        for (var i = 0; i < 3; i++)
            geometry.Stations.Add(new StationState { Id = $"XX.S{i}", Lon = 13.1 + 0.2 * i, Lat = 42.6 + 0.15 * i, DepthKm = -0.3 });
        var rnd = new Random(3);
        for (var e = 0; e < 20; e++)
        {
            geometry.Events.Add(new EventState { Id = $"e{e}", Lon = 13.1 + 0.4 * rnd.NextDouble(), Lat = 42.6 + 0.3 * rnd.NextDouble(), DepthKm = 4 + 10 * rnd.NextDouble(), Reference = DateTime.UnixEpoch });
            for (var s = 0; s < geometry.Stations.Count; s++)
                geometry.Arrivals.Add(new Observation { Event = e, Station = s, Phase = Phase.P, Sigma = 0.05 });
        }
        var settings = new TomographySettings
        {
            RayMethod = RayMethod.FastMarching, UseOpenCl = false, InvertS = false, Iterations = 1, DampingVelocity = 1, Smoothing = 2,
            OutlierMads = 100, MaxAbsResidualSeconds = 100
        };
        var pattern = new ResolutionPattern { IsCheckerboard = true, CellHorizontalKm = 20, CellVerticalKm = 10, AmplitudePercent = 5 };
        var dir = Path.Combine(Path.GetTempPath(), $"tomostar_{Guid.NewGuid():N}");
        var synthetic = Path.Combine(dir, "synthetic", "tables");
        var builds = new List<bool>();
        try
        {
            TomoStar.Core.Tomography.ResolutionTests.Velocity(grid, settings, geometry, vp0, vs0, pattern, Phase.P, 0.005, 1, dir,
                log: m => { if (m.StartsWith("Travel-time tables:")) lock (builds) builds.Add(Directory.Exists(synthetic)); });
            Assert.True(builds.Count >= 2, $"{builds.Count} table builds logged");
            Assert.All(builds.Skip(1), present => Assert.False(present));
        }
        finally
        {
            if (Directory.Exists(dir)) Directory.Delete(dir, true);
        }
    }

    /// <summary>
    /// The synthetic data of a resolution test keep the uncertainty each arrival has in the real inversion (so the data
    /// weigh against damping and smoothing as they do there), and their noise follows it: the median pick gets the
    /// requested level, a pick ten times as uncertain ten times as much. Before, every arrival took the noise level as its
    /// uncertainty, which with INGV classes (0.1-3 s) against a residual spread of 0.1 s was another inversion.
    /// </summary>
    [Fact]
    public void SyntheticDataKeepThePickUncertainties()
    {
        var grid = new SphericalGrid(LocalGrid);
        var bg = VelocityModel1D.FromLayers("bg", [(0, 5.8, 3.3)], 30);
        var (vp0, vs0) = TravelTimeTomography.StartingModel(grid, bg);
        var geometry = new ObservationSet();
        var n = 0;
        for (var i = 0; i < 5; i++)
        for (var j = 0; j < 5; j++)
            geometry.Stations.Add(new StationState { Id = $"XX.S{n++:00}", Lon = 13.05 + 0.12 * i, Lat = 42.55 + 0.1 * j, DepthKm = -0.3 });
        var rnd = new Random(7);
        for (var e = 0; e < 60; e++)
        {
            geometry.Events.Add(new EventState { Id = $"e{e}", Lon = 13.05 + 0.5 * rnd.NextDouble(), Lat = 42.55 + 0.4 * rnd.NextDouble(), DepthKm = 4 + 14 * rnd.NextDouble(), Reference = DateTime.UnixEpoch });
            for (var st = 0; st < geometry.Stations.Count; st++)
                geometry.Arrivals.Add(new Observation { Event = e, Station = st, Phase = Phase.P, Sigma = st % 4 == 0 ? 1.0 : 0.1 });
        }
        var settings = new TomographySettings
        {
            RayMethod = RayMethod.Straight, InvertS = false, Iterations = 1, DampingVelocity = 1e6, Smoothing = 0, OutlierMads = 1000, MaxAbsResidualSeconds = 1000
        };
        // No pattern and an inversion that cannot move: the initial residuals are the noise itself.
        var pattern = new ResolutionPattern { IsCheckerboard = true, CellHorizontalKm = 20, CellVerticalKm = 10, AmplitudePercent = 0 };
        var dir = Path.Combine(Path.GetTempPath(), $"tomostar_{Guid.NewGuid():N}");
        try
        {
            var r = TomoStar.Core.Tomography.ResolutionTests.Velocity(grid, settings, geometry, vp0, vs0, pattern, Phase.P, 0.05, 3, dir);
            var data = r.Velocity!.Data.Arrivals;
            Assert.Equal(geometry.Arrivals.Count, data.Count);
            Assert.All(data, a => Assert.Contains(a.Sigma, new[] { 0.1, 1.0 }));
            double Spread(double sigma) => Math.Sqrt(data.Where(a => a.Sigma == sigma).Average(a => a.InitialResidual * a.InitialResidual));
            Assert.InRange(Spread(0.1), 0.04, 0.06);
            Assert.InRange(Spread(1.0), 0.4, 0.6);
        }
        finally
        {
            if (Directory.Exists(dir)) Directory.Delete(dir, true);
        }
    }

    /// <summary>
    /// Damping and smoothing act per node: values measured on one node spacing are flagged on another, not on the same
    /// spacing elsewhere, nor when they were never measured.
    /// </summary>
    [Fact]
    public void RegularisationKnowsTheGridItWasChosenOn()
    {
        var coarse = TomoStar.Core.Geo.GridDefinition.FromSpacing(12.9, 13.55, 42.45, 43.1, -2, 20, 10, 2);
        var fine = TomoStar.Core.Geo.GridDefinition.FromSpacing(12.9, 13.55, 42.45, 43.1, -2, 20, 2, 1.5);
        var shifted = TomoStar.Core.Geo.GridDefinition.FromSpacing(13.0, 13.65, 42.5, 43.15, -2, 20, 2, 1.5);
        var s = new TomographySettings();
        Assert.True(s.RegularisationFits(fine));
        s.RegularisationChosenOn = coarse;
        Assert.False(s.RegularisationFits(fine));
        s.RegularisationChosenOn = fine;
        Assert.True(s.RegularisationFits(shifted));
        Assert.True(s.Clone().RegularisationChosenOn == fine);
    }

    /// <summary>Damping is the inverse of the prior spread of a node: 200 leaves 0.5 %, 20 leaves 5 %.</summary>
    [Fact]
    public void DampingIsExplainedAsAPriorSpread()
    {
        Assert.Contains("0.5 %", ParameterAdvisor.DampingMeaning(200));
        Assert.Contains("5 %", ParameterAdvisor.DampingMeaning(20));
        Assert.Equal("largest", ParameterAdvisor.EdgeOfRange(500, [1, 10, 500]));
        Assert.Equal("smallest", ParameterAdvisor.EdgeOfRange(1, [1, 10, 500]));
        Assert.Null(ParameterAdvisor.EdgeOfRange(10, [1, 10, 500]));
    }

    [Fact]
    public void APairedSparseEventKeepsItsPositionWhileItsOriginTimeIsEstimated()
    {
        var grid = new SphericalGrid(new GridDefinition { MinLon = 13, MaxLon = 13.5, MinLat = 42, MaxLat = 42.5,
            MinDepthKm = -1, MaxDepthKm = 25, Nx = 7, Ny = 7, Nz = 8 });
        var origin = new DateTime(2021, 1, 1, 0, 0, 0, DateTimeKind.Utc);
        var c = new Catalogue();
        c.Stations.Add(new StationRecord { Id = "XX.A", Lon = 13.1, Lat = 42.1 });
        var ev = new EventRecord { Id = "paired", Lon = 13.3, Lat = 42.3, DepthKm = 12, OriginTime = origin };
        var distance = (GeoMath.ToCartesian(13.3, 42.3, 12) - GeoMath.ToCartesian(13.1, 42.1, 0)).Length;
        foreach (var phase in new[] { Phase.P, Phase.S }) ev.Picks.Add(new PickRecord { StationId = "XX.A", Phase = phase,
            Time = origin.AddSeconds(distance / (phase == Phase.P ? 5.8 : 3.4) + 1.2), Sigma = .1 });
        c.Events.Add(ev);
        Assert.Empty(ObservationSet.FromCatalogue(c, grid, true, true).Arrivals);
        var data = ObservationSet.FromCatalogue(c, grid, true, true, 2, fixSparsePositions: true);
        Assert.Equal(2, data.Arrivals.Count);
        Assert.True(data.Events[0].PositionFixed);
        Assert.False(data.Events[0].Outside);
        Assert.False(data.Events[0].Fixed);
        Assert.True(data.CloneGeometry().Events[0].PositionFixed);
        var work = Path.Combine(Path.GetTempPath(), "tomostar_sparse_" + Guid.NewGuid().ToString("N"));
        try
        {
            var settings = new TomographySettings { RayMethod = RayMethod.Straight, UseOpenCl = false, Iterations = 3,
                DampingVelocity = 1000, Smoothing = 1, DampingHypocentre = .01, JointHypocentres = true,
                MaxAbsResidualSeconds = 100, OutlierMads = 100, LsqrIterations = 500, LsqrTolerance = 1e-10 };
            var result = new TravelTimeTomography(grid, settings, work).Run(data,
                Enumerable.Repeat(5.8, grid.Count).ToArray(), Enumerable.Repeat(3.4, grid.Count).ToArray());
            var solved = result.Data.Events[0];
            Assert.Equal(13.3, solved.Lon, 10); Assert.Equal(42.3, solved.Lat, 10); Assert.Equal(12, solved.DepthKm, 10);
            Assert.InRange(solved.T0, 1.19, 1.21);
            Assert.True(result.Iterations[^1].Rms < .001);
        }
        finally { if (Directory.Exists(work)) Directory.Delete(work, true); }
    }

    /// <summary>Vp/Vs below sqrt(2) means a negative Poisson's ratio: the default bound excludes it.</summary>
    [Fact]
    public void DefaultVpVsBoundKeepsPoissonsRatioPositive() => Assert.Equal(Math.Sqrt(2), new TomographySettings().VpVsMin, 12);
}
