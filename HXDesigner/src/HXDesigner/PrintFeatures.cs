// contract-block: manufacturing
//
// PrintFeatures.cs — DfAM as traceable geometry, not slicer folklore
// (report 05 pattern 7, "the most undervalued of the seven"): the IO
// supports and the depowdering web are parametric parts of the model
// that travel in the contract, and the interference check proves they
// never invade a fluid channel.
//
// Lattice is the right tool HERE - these genuinely are beam networks
// - and the sampling step is DERIVED from the active voxel
// (ds <= h_vox / 3, report 05 SS3.8a), never a literal: the demo's
// 5-um constant oversamples a 0.3 mm voxel by 60x.
//

using System;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public partial class HXCore
    {
        /// <summary>Support struts under the four horizontal port
        /// tubes: part of the piece, angled at the roof slope so the
        /// struts themselves print. Beam radius derives from the
        /// shell thickness.</summary>
        public Voxels voxIoSupports()
        {
            var p = m_p;
            float rBeam = 0.5f * p.ShellThicknessMm;
            float fDrop = p.PortRadiusMm + 2f * p.ShellThicknessMm;
            var lat = new Lattice();
            foreach ((_, _, Vector3 seed) in PortSeeds())
            {
                // two struts per port, leaning at the roof slope.
                float dz = fDrop;
                float dy = fDrop / MathF.Tan(
                    HXParameters.RoofSlopeDeg * MathF.PI / 180f);
                // struts start on the OUTER face of the tube wall:
                // starting on the bore surface put the beam radius
                // inside the fluid, and the interference check
                // caught it (its whole job).
                var vecTop = new Vector3(seed.X, seed.Y,
                                         seed.Z - p.PortRadiusMm
                                         - p.ShellThicknessMm
                                         - 0.5f * p.ShellThicknessMm);
                lat.AddBeam(vecTop,
                            new Vector3(seed.X, seed.Y - dy,
                                        seed.Z - p.PortRadiusMm - dz),
                            rBeam, rBeam, true);
                lat.AddBeam(vecTop,
                            new Vector3(seed.X, seed.Y + dy,
                                        seed.Z - p.PortRadiusMm - dz),
                            rBeam, rBeam, true);
            }
            return new Voxels(lat);
        }

        /// <summary>The depowder web: grooves CUT INTO the bottom
        /// face where the part meets the build plate, so powder
        /// escapes and the part releases. Groove pitch derives from
        /// the column width; beam step from the voxel rule.</summary>
        public Voxels voxPrintWeb(Voxels voxSolid)
        {
            var p = m_p;
            voxSolid.CalculateProperties(out _, out BBox3 oBox);
            float zBase = oBox.vecMin.Z;
            float rGroove = p.ShellThicknessMm;
            float fPitch = 0.5f * p.ColumnWidthMm;
            var lat = new Lattice();
            for (float x = oBox.vecMin.X; x <= oBox.vecMax.X;
                 x += fPitch)
                lat.AddBeam(new Vector3(x, oBox.vecMin.Y, zBase),
                            new Vector3(x, oBox.vecMax.Y, zBase),
                            rGroove, rGroove, true);
            for (float y = oBox.vecMin.Y; y <= oBox.vecMax.Y;
                 y += fPitch)
                lat.AddBeam(new Vector3(oBox.vecMin.X, y, zBase),
                            new Vector3(oBox.vecMax.X, y, zBase),
                            rGroove, rGroove, true);
            return new Voxels(lat);
        }
    }
}
