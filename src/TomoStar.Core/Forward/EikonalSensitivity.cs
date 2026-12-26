// Copyright 2026 Matteo Mangiagalli
// SPDX-License-Identifier: Apache-2.0

using TomoStar.Core.Geo;

namespace TomoStar.Core.Forward;

/// <summary>
/// Slowness derivative of a CPU fast-marching table, including its second-order upwind
/// stencil, point-source seeds and the velocity interpolation onto the forward grid.
/// These derivatives are distinct from geometric ray lengths on a coarse forward grid.
/// </summary>
public sealed class EikonalSensitivity
{
    private readonly TravelTimeTable _table;
    private readonly SphericalGrid _grid, _inversion;
    private readonly GridMetric _metric;
    private readonly double[] _slow, _inversionSlow;
    private readonly bool _fixedOutside;

    public EikonalSensitivity(TravelTimeTable table, SphericalGrid inversion, double[] forwardSlowness,
        double[] inversionSlowness, bool fixedOutside = true)
    {
        _fixedOutside = fixedOutside;
        _table = table; _grid = table.Grid; _inversion = inversion;
        _metric = new GridMetric(_grid); _slow = forwardSlowness; _inversionSlow = inversionSlowness;
        if (!table.Header.HasEikonalStencil)
            throw new ArgumentException("The discrete sensitivity requires a recorded CPU fast-marching stencil.", nameof(table));
    }

    private readonly record struct Term(int First, int Second, double Effective, double H, double FirstTime);

    public Dictionary<int, double> Compute(double lon, double lat, double depthKm, CancellationToken ct = default)
    {
        var adjoint = new Dictionary<int, double>();
        var queue = new PriorityQueue<int, double>();
        var result = new Dictionary<int, double>();
        var nodes = new int[8]; var weights = new double[8];
        _grid.TrilinearWeights(lon, lat, depthKm, nodes, weights);
        for (var n = 0; n < 8; n++) Add(nodes[n], weights[n]);
        var terms = new Term[3];
        int nx = _grid.Nx, ny = _grid.Ny, nz = _grid.Nz, nxy = nx * ny;
        var count = 0;
        while (queue.TryDequeue(out var node, out _))
        {
            if ((++count & 4095) == 0) ct.ThrowIfCancellationRequested();
            var multiplier = adjoint[node];
            if (Math.Abs(multiplier) < 1e-14) continue;
            if ((_table.EikonalStencil(node) & 512) != 0) { Seed(node, multiplier); continue; }
            var (i, j, k) = _grid.Decompose(node);
            var time = (double)_table.Node(node);
            var used = 0;
            Axis(node, i, nx, 1, _metric.HLon[k * ny + j]);
            Axis(node, j, ny, nx, _metric.HLat[k]);
            Axis(node, k, nz, nxy, _metric.HR);
            for (var a = 1; a < used; a++)
            {
                var term = terms[a]; var b = a - 1;
                while (b >= 0 && terms[b].Effective > term.Effective) { terms[b + 1] = terms[b]; b--; }
                terms[b + 1] = term;
            }
            var selected = used;
            if (selected == 0) throw new InvalidOperationException($"No causal sensitivity stencil at node {node}.");
            double denominator = 0;
            for (var q = 0; q < selected; q++) denominator += (time - terms[q].Effective) / (terms[q].H * terms[q].H);
            if (!(denominator > 0)) throw new InvalidOperationException($"Noncausal sensitivity denominator at node {node}.");
            Map(node, multiplier * _slow[node] / denominator);
            for (var q = 0; q < selected; q++)
            {
                var term = terms[q];
                var factor = multiplier * (time - term.Effective) / (term.H * term.H * denominator);
                Add(term.First, factor * (term.Second >= 0 ? 4.0 / 3 : 1));
                if (term.Second >= 0) Add(term.Second, -factor / 3);
            }

            void Axis(int index, int position, int length, int stride, double h)
            {
                var axis = stride == 1 ? 0 : stride == nx ? 1 : 2;
                var code = (_table.EikonalStencil(index) >> (3 * axis)) & 7;
                if ((code & 1) == 0) return;
                var direction = (code & 2) != 0 ? stride : -stride;
                var firstIndex = index + direction; var t1 = (double)_table.Node(firstIndex);
                var secondIndex = (code & 4) != 0 ? index + 2 * direction : -1;
                var t2 = secondIndex >= 0 ? _table.Node(secondIndex) : 0;
                terms[used++] = new Term(firstIndex, secondIndex, secondIndex >= 0 ? (4 * t1 - t2) / 3 : t1,
                    secondIndex >= 0 ? 2 * h / 3 : h, t1);
            }
        }
        return result;

        void Add(int index, double value)
        {
            if (value == 0) return;
            if (adjoint.TryGetValue(index, out var old)) adjoint[index] = old + value;
            else { adjoint[index] = value; queue.Enqueue(index, -_table.Node(index)); }
        }

        void Map(int index, double value)
        {
            if (Math.Abs(value) < 1e-14) return;
            var (i, j, k) = _grid.Decompose(index);
            var lo = _grid.LonDeg[i]; var la = _grid.LatDeg[j]; var de = _grid.DepthKm[k];
            if (_fixedOutside && !_inversion.Contains(lo, la, de, 1e-6)) return;
            _inversion.TrilinearWeights(lo, la, de, nodes, weights);
            for (var n = 0; n < 8; n++)
            {
                if (weights[n] == 0) continue;
                var target = nodes[n];
                // s_forward = 1 / interpolate(v_inversion), v_inversion = 1 / s_inversion.
                var derivative = value * weights[n] * Math.Pow(_slow[index] / _inversionSlow[target], 2);
                result[target] = result.GetValueOrDefault(target) + derivative;
            }
        }

        void Seed(int index, double multiplier)
        {
            var dep = Math.Clamp(_table.Header.DepthKm, _grid.DepthKm[0], _grid.DepthKm[^1]);
            var source = GeoMath.ToCartesian(_table.Header.Lon, _table.Header.Lat, dep);
            var delta = _grid.Cartesian(index) - source; var distance = delta.Length;
            var pieces = Math.Max(1, (int)Math.Ceiling(distance / Math.Max(1e-6, .5 * _grid.MinSpacingKm())));
            var seedNodes = new int[8]; var seedWeights = new double[8];
            for (var piece = 0; piece < pieces; piece++)
            {
                var point = GeoMath.FromCartesian(source + delta * ((piece + .5) / pieces));
                _grid.TrilinearWeights(point.Lon, point.Lat, point.DepthKm, seedNodes, seedWeights);
                for (var n = 0; n < 8; n++) if (seedWeights[n] != 0) Map(seedNodes[n], multiplier * distance / pieces * seedWeights[n]);
            }
        }
    }
}
