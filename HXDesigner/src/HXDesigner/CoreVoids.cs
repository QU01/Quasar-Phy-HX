// contract-block: surface_side
//
// CoreVoids.cs — THE FLUID VOIDS. Pattern 1 of report 05, elevated to
// an invariant: what the thermal model computes is the fluid domain
// (A, D_h, sigma, V), and what gets manufactured is its complement.
// The walls are never constructed - they are DERIVED (WallShell.cs).
//
// Each side is ONE implicit field: offset-strip channels (flow along
// z, self-supporting in the build direction), open distributor strips
// at both ends of each layer, an external header column per side, and
// a teardrop port per end. Implicit, not lattice: the core has a
// formula, so it is evaluated on the grid in O(N) with no sampling
// parameter (report 05 SS3.8b).
//
// Counterflow: hot enters at z-, leaves at z+; cold enters at z+,
// leaves at z-. Hot headers live at x < 0, cold headers at x > X, so
// the two never meet outside the core; inside it they are separated
// by the plates, by parametrisation - and then VERIFIED (Sealing.cs),
// because imposing is not verifying.
//

using System;
using System.Collections.Generic;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public partial class HXCore
    {
        readonly HXParameters m_p;

        public HXParameters P => m_p;

        public HXCore(HXParameters p)
        {
            m_p = p;
        }

        /// <summary>Seed points inside each declared port, for S2.
        /// (side, portName, point).</summary>
        public List<(string Side, string Name, Vector3 Seed)>
            PortSeeds()
        {
            var p = m_p;
            float yc = 0.5f * p.CoreYMm;
            float xin = -p.ColumnWidthMm - 0.5f * PortLengthMm;
            float xout = p.CoreXMm + p.ColumnWidthMm
                         + 0.5f * PortLengthMm;
            return new List<(string, string, Vector3)>
            {
                ("hot", "hot_in",
                 new Vector3(xin, yc, -0.5f * p.DistributorDepthMm)),
                ("hot", "hot_out",
                 new Vector3(xin, yc,
                             p.CoreZMm + 0.5f * p.DistributorDepthMm)),
                ("cold", "cold_in",
                 new Vector3(xout, yc,
                             p.CoreZMm + 0.5f * p.DistributorDepthMm)),
                ("cold", "cold_out",
                 new Vector3(xout, yc, -0.5f * p.DistributorDepthMm)),
            };
        }

        public float PortLengthMm => m_p.ColumnWidthMm;

        // ---- layer bookkeeping ----

        (float lo, float hi) LayerY(bool bHot, int k)
        {
            float y0 = k * m_p.StackPeriodMm;
            if (bHot)
                return (y0 + m_p.PlateThicknessMm,
                        y0 + m_p.PlateThicknessMm
                           + m_p.PlateSpacingHotMm);
            float lo = y0 + 2f * m_p.PlateThicknessMm
                       + m_p.PlateSpacingHotMm;
            return (lo, lo + m_p.PlateSpacingColdMm);
        }

        // ---- the one field per side ----

        float fSideVoid(in Vector3 v, bool bHot)
        {
            var p = m_p;
            float X = p.CoreXMm;
            float Z = p.CoreZMm;
            float D = p.DistributorDepthMm;
            float sep = p.PlateThicknessMm;
            float wc = p.ColumnWidthMm;
            float d = float.MaxValue;

            for (int k = 0; k < p.PatchPeriods; k++)
            {
                (float yLo, float yHi) = LayerY(bHot, k);
                if (v.Y < yLo - 2f * p.StackPeriodMm
                    || v.Y > yHi + 2f * p.StackPeriodMm)
                    continue;

                // 1) the finned core: channels along z, strips offset
                // by half a pitch every strip length.
                d = MathF.Min(d, fChannels(v, yLo, yHi, X, Z));

                // 2) distributor strips and header columns live
                // in Headers.cs (file <-> contract block rule).
                d = MathF.Min(d, fLayerStrips(v, bHot, yLo, yHi));
            }

            d = MathF.Min(d, fHeaderColumns(v, bHot));

            // 4) the ports (Ports.cs).
            d = MathF.Min(d, fPorts(v, bHot));
            return d;
        }

        float fChannels(in Vector3 v, float yLo, float yHi,
                        float X, float Z)
        {
            var p = m_p;
            float ls = p.StripLengthMm;
            float pitch = p.FinPitchMm;
            float half = 0.5f * (pitch - p.FinThicknessMm);
            int j = (int)MathF.Floor(v.Z / ls);
            float d = float.MaxValue;
            for (int jj = j - 1; jj <= j + 1; jj++)
            {
                if (jj < 0 || jj >= p.PatchStrips)
                    continue;
                float xOff = (jj % 2) * 0.5f * pitch;
                // FULL channels only: the offset pattern clipped to
                // [0, X] would open PARTIAL edge channels - S5 found
                // the cold-side one as a certain powder trap (2.5 mm
                // wide, no exit), and the contract's pattern counts
                // whole cells anyway. A border half-channel becomes
                // wall, by design.
                float fIdx = MathF.Floor((v.X - xOff) / pitch);
                float xc = xOff + (fIdx + 0.5f) * pitch;
                float dx;
                if (xc - half < 0f || xc + half > X)
                    dx = float.MaxValue;
                else
                {
                    float xm = v.X - xOff - pitch * fIdx;
                    dx = MathF.Abs(xm - 0.5f * pitch) - half;
                }
                // The REAL folded fin is t*(h+s): the vertical wall
                // PLUS a horizontal crest running along the plate,
                // alternating floor/ceiling cell by cell (that is
                // what a corrugated strip fin is). The first SDF
                // drew only the wall - and the interior pattern
                // window caught it: -25.6 % metal, hidden in the
                // full window by a compensating +17 % edge belt.
                bool bCrestFloor = (((int)fIdx + jj) & 1) == 0;
                float yLoC = p.FoldedFin && bCrestFloor
                    ? yLo + p.FinThicknessMm : yLo;
                float yHiC = p.FoldedFin || bCrestFloor
                    ? yHi : yHi - p.FinThicknessMm;
                if (p.FoldedFin && !bCrestFloor)
                    yHiC = yHi - p.FinThicknessMm;
                // End strips extend INTO their distributor: the
                // geometry is unchanged (the extension is contained
                // in the open strip), but the interior distance field
                // at the seam becomes exact. A CSG min() of abutting
                // boxes is exact OUTSIDE and understates the interior
                // distance at seams - and the native erosion cuts on
                // those understated values: measured, every strip-0
                // channel detached from its distributor under a ball
                // that physically fits with 1 mm to spare.
                float zLo = jj == 0
                    ? -0.5f * m_p.DistributorDepthMm : jj * ls;
                float zHi = jj == m_p.PatchStrips - 1
                    ? Z + 0.5f * m_p.DistributorDepthMm
                    : (jj + 1) * ls;
                float dz = MathF.Max(zLo - v.Z, v.Z - zHi);
                float dy = MathF.Max(yLoC - v.Y, v.Y - yHiC);
                float dxc = MathF.Max(0f - v.X, v.X - X);
                d = MathF.Min(d, MathF.Max(
                    MathF.Max(dx, dz), MathF.Max(dy, dxc)));
            }
            return d;
        }

        // ---- voxelisation, one call per side ----

        /// <summary>Bounds of ONE side's void (tight: a side never
        /// reaches past the far edge of the core, so evaluating the
        /// other side's header span would be pure waste - the
        /// implicit evaluation is the cost driver of the layer).</summary>
        BBox3 oSideBounds(bool bHot)
        {
            var p = m_p;
            float m = p.ShellThicknessMm + p.PortRadiusMm;
            float xLo = bHot
                ? -p.ColumnWidthMm - PortLengthMm - m
                : p.PlateThicknessMm - m;
            float xHi = bHot
                ? p.CoreXMm - p.PlateThicknessMm + m
                : p.CoreXMm + p.ColumnWidthMm + PortLengthMm + m;
            return new BBox3(
                new Vector3(xLo, -m, -p.DistributorDepthMm - m),
                new Vector3(xHi, p.CoreYMm + m,
                            p.CoreZMm + p.DistributorDepthMm
                            + p.ColumnWidthMm + m));
        }

        /// <summary>Both sides' bounds united (analysis domain).</summary>
        public BBox3 oSideBounds()
        {
            BBox3 a = oSideBounds(true);
            BBox3 b = oSideBounds(false);
            return new BBox3(
                Vector3.Min(a.vecMin, b.vecMin),
                Vector3.Max(a.vecMax, b.vecMax));
        }

        /// <summary>The RAW void of one side, before the mutual
        /// subtraction of WallShell.cs.</summary>
        public Voxels voxSideVoidRaw(bool bHot)
        {
            var oField = new BoundedField(
                v => fSideVoid(v, bHot), oSideBounds(bHot));
            return new Voxels(oField);
        }

        /// <summary>The INTERIOR core window: one cell of margin in
        /// x and one strip in z. The pattern relation (V = counts x
        /// V_cell) is a property of the periodic interior; on a
        /// 12-cell patch the edge belt (suppressed border half-
        /// channels, clipped fins) dominates and the full-window
        /// number swings with the voxel (-7 % at 0.3, +12 % at
        /// 0.15). The full-window residual is still published - it
        /// IS the declared edge effect.</summary>
        public Voxels voxCoreWindowInterior(Voxels voxSide)
        {
            var p = m_p;
            var oBox = new BBox3(
                new Vector3(p.FinPitchMm, 0f, p.StripLengthMm),
                new Vector3(p.CoreXMm - p.FinPitchMm, p.CoreYMm,
                            p.CoreZMm - p.StripLengthMm));
            return voxSide.voxTrim(oBox);
        }

        public long InteriorPatternCells()
            => (long)(m_p.PatchCells - 2) * m_p.PatchPeriods
               * (m_p.PatchStrips - 2);

        /// <summary>The core-only window, used by the area parity:
        /// the analytic target counts the finned core, so the
        /// measurement cuts the same window.</summary>
        public Voxels voxCoreWindow(Voxels voxSide)
        {
            var p = m_p;
            var oBox = new BBox3(
                new Vector3(0f, 0f, 0f),
                new Vector3(p.CoreXMm, p.CoreYMm, p.CoreZMm));
            return voxSide.voxTrim(oBox);
        }
    }
}
