// Copyright 2026 Matteo Mangiagalli
// SPDX-License-Identifier: Apache-2.0

using TomoStar.Core.Compute;
using TomoStar.Core.Forward;
using TomoStar.Core.Geo;
using TomoStar.Core.Model;

namespace TomoStar.Tests;

/// <summary>
/// Travel-time tables of several models share a folder: a table in another model must not be written over one that is
/// open (on Windows that fails with "access to the path is denied"), and old ones must not pile up.
/// </summary>
public class TravelTimeTableCacheTests
{
    private static readonly GridDefinition Grid = new()
    {
        MinLon = 13.0, MaxLon = 13.3, MinLat = 42.5, MaxLat = 42.8, MinDepthKm = -1, MaxDepthKm = 15, Nx = 7, Ny = 7, Nz = 5
    };

    private static ForwardModel Model(double vp) =>
        ForwardModel.From1D(Grid, VelocityModel1D.FromLayers("test", [(0, vp, vp / 1.75), (8, vp + 0.6, (vp + 0.6) / 1.75)], 20));

    [Fact]
    public void RequiredCpuStencilDoesNotReuseOrReplaceAnOpenTableWithoutIt()
    {
        var dir = Path.Combine(Path.GetTempPath(), $"tomostar_stencil_cache_{Guid.NewGuid():N}");
        try
        {
            List<TableSource> sources = [new("XX.A", 13.1, 42.6, 0)];
            var model = Model(5.5); string path; TravelTimeTableHeader header; double[] values;
            using (var original = TravelTimeTableSet.Build(model, sources, [Phase.P], dir, null))
            {
                var table = original.Get("XX.A", Phase.P)!; path = table.Path; header = table.Header;
                values = Enumerable.Range(0, table.Grid.Count).Select(n => (double)table.Node(n)).ToArray();
            }
            header.Solver = "OpenCL field without CPU stencil";
            TravelTimeTable.Write(path, header, values);
            using var heldOpen = TravelTimeTable.Open(path);
            Assert.False(heldOpen.Header.HasEikonalStencil);
            var before = heldOpen.Time(13.15, 42.65, 5);
            using var exact = TravelTimeTableSet.Build(model, sources, [Phase.P], dir, null, requireEikonalStencil: true);
            Assert.True(exact.Get("XX.A", Phase.P)!.Header.HasEikonalStencil);
            Assert.NotEqual(path, exact.Get("XX.A", Phase.P)!.Path);
            Assert.Equal(before, heldOpen.Time(13.15, 42.65, 5));
        }
        finally { try { Directory.Delete(dir, true); } catch (IOException) { } }
    }

    [Fact]
    public void AnotherModelDoesNotReplaceOpenTables()
    {
        var kept = ComputeSettings.TableVariantsKept;
        ComputeSettings.TableVariantsKept = 3;
        var dir = Path.Combine(Path.GetTempPath(), $"tomostar_cache_{Guid.NewGuid():N}");
        try
        {
            List<TableSource> sources = [new("XX.A", 13.1, 42.6, 0), new("XX.B", 13.2, 42.7, 0)];
            using var a = TravelTimeTableSet.Build(Model(5.5), sources, [Phase.P], dir, null);
            var before = a.Get("XX.A", Phase.P)!.Time(13.15, 42.65, 5);
            using var b = TravelTimeTableSet.Build(Model(6.0), sources, [Phase.P], dir, null);

            Assert.NotEqual(a.Get("XX.A", Phase.P)!.Path, b.Get("XX.A", Phase.P)!.Path);
            Assert.Equal(before, a.Get("XX.A", Phase.P)!.Time(13.15, 42.65, 5));
            Assert.True(b.Get("XX.A", Phase.P)!.Time(13.15, 42.65, 5) < before);

            // The same model again reuses its files.
            using var c = TravelTimeTableSet.Build(Model(5.5), sources, [Phase.P], dir, null);
            Assert.Equal(a.Get("XX.A", Phase.P)!.Path, c.Get("XX.A", Phase.P)!.Path);

            // Old models are pruned: the current table and a few others per station and phase.
            for (var v = 0; v < 6; v++) TravelTimeTableSet.Build(Model(4.0 + 0.1 * v), sources, [Phase.P], dir, null).Dispose();
            Assert.True(Directory.GetFiles(dir, "XX.A.P.*.qttb").Length <= 4);
            Assert.Empty(Directory.GetFiles(dir, "*.tmp"));
        }
        finally
        {
            ComputeSettings.TableVariantsKept = kept;
            try { Directory.Delete(dir, true); } catch (IOException) { }
        }
    }

    /// <summary>
    /// With no spare variants the tables of the previous model are removed before the new ones are computed, so the old
    /// and the new set are never on disk together.
    /// </summary>
    [Fact]
    public void OldTablesAreRemovedBeforeTheNewOnesAreComputed()
    {
        var dir = Path.Combine(Path.GetTempPath(), $"tomostar_cache_early_{Guid.NewGuid():N}");
        var kept = ComputeSettings.TableVariantsKept;
        try
        {
            List<TableSource> sources = [new("XX.A", 13.1, 42.6, 0), new("XX.B", 13.2, 42.7, 0)];
            ComputeSettings.TableVariantsKept = 0;
            string[] old;
            using (var a = TravelTimeTableSet.Build(Model(5.5), sources, [Phase.P], dir, null))
                old = sources.Select(s => a.Get(s.StationId, Phase.P)!.Path).ToArray();
            var seen = new List<int>();
            var progress = new SynchronousProgress(_ => { lock (seen) seen.Add(old.Count(File.Exists)); });
            using var b = TravelTimeTableSet.Build(Model(6.0), sources, [Phase.P], dir, null, progress);
            Assert.NotEmpty(seen);
            Assert.All(seen, n => Assert.Equal(0, n));
            Assert.Equal(2, Directory.GetFiles(dir, "*.qttb").Length);
        }
        finally
        {
            ComputeSettings.TableVariantsKept = kept;
            try { Directory.Delete(dir, true); } catch (IOException) { }
        }
    }

    private sealed class SynchronousProgress(Action<(double, string)> report) : IProgress<(double, string)>
    {
        public void Report((double, string) value) => report(value);
    }

    [Fact]
    public void KeptVariantsCanBeLoweredToTheTablesInUse()
    {
        var dir = Path.Combine(Path.GetTempPath(), $"tomostar_cache_kept_{Guid.NewGuid():N}");
        var kept = ComputeSettings.TableVariantsKept;
        try
        {
            List<TableSource> sources = [new("XX.A", 13.1, 42.6, 0)];
            ComputeSettings.TableVariantsKept = 0;
            for (var v = 0; v < 4; v++) TravelTimeTableSet.Build(Model(4.0 + 0.1 * v), sources, [Phase.P, Phase.S], dir, null).Dispose();
            Assert.Single(Directory.GetFiles(dir, "XX.A.P.*.qttb"));
            Assert.Single(Directory.GetFiles(dir, "XX.A.S.*.qttb"));
            // The table left is the one of the last model, and it is reused.
            using var again = TravelTimeTableSet.Build(Model(4.3), sources, [Phase.P], dir, null);
            Assert.Equal(Directory.GetFiles(dir, "XX.A.P.*.qttb")[0], again.Get("XX.A", Phase.P)!.Path);
            ComputeSettings.TableVariantsKept = -2;
            Assert.Equal(0, ComputeSettings.TableVariantsKept);
        }
        finally
        {
            ComputeSettings.TableVariantsKept = kept;
            try { Directory.Delete(dir, true); } catch (IOException) { }
        }
    }
}
