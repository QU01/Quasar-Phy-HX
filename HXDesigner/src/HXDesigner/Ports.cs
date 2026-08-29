// contract-block: manifolds
//
// Ports.cs — the four ports, one per header column. A port is a
// horizontal bore (axis x) with a TEARDROP crown: the 45-degree wedge
// above the bore makes it printable with no internal support, which
// no slicer could add inside a closed channel anyway. The external
// support under the port tube is PrintFeatures.cs.
//
// Counterflow port map: hot_in at z- / hot_out at z+ (x < 0 side);
// cold_in at z+ / cold_out at z- (x > X side).
//

using System;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public partial class HXCore
    {
        /// <summary>Both ports of one side.</summary>
        float fPorts(in Vector3 v, bool bHot)
        {
            var p = m_p;
            float yc = 0.5f * p.CoreYMm;
            float r = p.PortRadiusMm;
            float D = p.DistributorDepthMm;
            float zLo = -0.5f * D;
            float zHi = p.CoreZMm + 0.5f * D;
            float d;
            if (bHot)
            {
                float x1 = -p.ColumnWidthMm + p.PlateThicknessMm;
                float x0 = -p.ColumnWidthMm - PortLengthMm;
                d = Sdf.fTeardropX(v, x0, x1, yc, zLo, r,
                                   HXParameters.RoofSlopeDeg);
                d = MathF.Min(d, Sdf.fTeardropX(v, x0, x1, yc, zHi, r,
                                   HXParameters.RoofSlopeDeg));
            }
            else
            {
                float x0 = p.CoreXMm + p.ColumnWidthMm
                           - p.PlateThicknessMm;
                float x1 = p.CoreXMm + p.ColumnWidthMm + PortLengthMm;
                d = Sdf.fTeardropX(v, x0, x1, yc, zHi, r,
                                   HXParameters.RoofSlopeDeg);
                d = MathF.Min(d, Sdf.fTeardropX(v, x0, x1, yc, zLo, r,
                                   HXParameters.RoofSlopeDeg));
            }
            return d;
        }

        /// <summary>Mouth planes of the two sides' port tubes (the
        /// outermost x of the open bore).</summary>
        public (float hotX, float coldX) PortMouthX()
        {
            float hot = -m_p.ColumnWidthMm - PortLengthMm;
            float cold = m_p.CoreXMm + m_p.ColumnWidthMm
                         + PortLengthMm;
            return (hot, cold);
        }

        /// <summary>The IO cuts: without them the derived shell caps
        /// every port mouth with a dome and the piece is BLIND - a
        /// defect the first smoke run of the S-checks found (every
        /// port orphaned). The cut re-runs the teardrop profile
        /// through the shell, leaving a clean wall ring.</summary>
        public Voxels voxIoCuts()
        {
            var p = m_p;
            float yc = 0.5f * p.CoreYMm;
            float D = p.DistributorDepthMm;
            float zLo = -0.5f * D;
            float zHi = p.CoreZMm + 0.5f * D;
            float cut = p.ShellThicknessMm
                        + 4f * p.VoxelSizeMm;
            (float hotX, float coldX) = PortMouthX();
            var oBounds = oSideBounds();
            float fCut(Vector3 v)
            {
                float d = Sdf.fTeardropX(v, hotX - cut, hotX + 2f * p.VoxelSizeMm,
                                         yc, zLo, p.PortRadiusMm,
                                         HXParameters.RoofSlopeDeg);
                d = MathF.Min(d, Sdf.fTeardropX(
                    v, hotX - cut, hotX + 2f * p.VoxelSizeMm,
                    yc, zHi, p.PortRadiusMm,
                    HXParameters.RoofSlopeDeg));
                d = MathF.Min(d, Sdf.fTeardropX(
                    v, coldX - 2f * p.VoxelSizeMm, coldX + cut,
                    yc, zHi, p.PortRadiusMm,
                    HXParameters.RoofSlopeDeg));
                d = MathF.Min(d, Sdf.fTeardropX(
                    v, coldX - 2f * p.VoxelSizeMm, coldX + cut,
                    yc, zLo, p.PortRadiusMm,
                    HXParameters.RoofSlopeDeg));
                return d;
            }
            var oGrow = new BBox3(
                new Vector3(oBounds.vecMin.X - 2f * cut,
                            oBounds.vecMin.Y,
                            oBounds.vecMin.Z),
                new Vector3(oBounds.vecMax.X + 2f * cut,
                            oBounds.vecMax.Y,
                            oBounds.vecMax.Z));
            return new Voxels(new BoundedField(fCut, oGrow));
        }
    }
}
