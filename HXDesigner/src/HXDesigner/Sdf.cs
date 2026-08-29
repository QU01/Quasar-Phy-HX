//
// Sdf.cs — shared implicit-field helpers (utility, not a contract
// subcomponent). The core is built from IMPLICIT FIELDS, not sampled
// lattices (report 05 SS3.8b): a surface with a formula is evaluated
// on the voxel grid in O(N), with no sampling parameter to tune and
// no oversampling possible. Lattice stays for what is genuinely a
// network of beams (the print web, the IO supports).
//
// The fields are conservative signed distances: exact for the axis-
// aligned pieces this design uses, and unions are plain min().
//

using System;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public static class Sdf
    {
        /// <summary>Axis-aligned box given by min/max corners.</summary>
        public static float fBox(in Vector3 v, in Vector3 lo,
                                 in Vector3 hi)
        {
            float dx = MathF.Max(lo.X - v.X, v.X - hi.X);
            float dy = MathF.Max(lo.Y - v.Y, v.Y - hi.Y);
            float dz = MathF.Max(lo.Z - v.Z, v.Z - hi.Z);
            float fInside = MathF.Max(dx, MathF.Max(dy, dz));
            if (fInside <= 0f)
                return fInside;
            float ox = MathF.Max(dx, 0f);
            float oy = MathF.Max(dy, 0f);
            float oz = MathF.Max(dz, 0f);
            return MathF.Sqrt(ox * ox + oy * oy + oz * oz);
        }

        /// <summary>A box whose +z face is a two-sided roof pitched
        /// along y at `slopeDeg` — the printable ceiling of a
        /// horizontal cavity (report 05 SS3.3: the printability
        /// constraint lives in the SHAPE, not in supports).</summary>
        public static float fRoofBox(in Vector3 v, in Vector3 lo,
                                     in Vector3 hi, float slopeDeg)
        {
            float fTan = MathF.Tan(slopeDeg * MathF.PI / 180f);
            float yc = 0.5f * (lo.Y + hi.Y);
            float yhw = 0.5f * (hi.Y - lo.Y);
            // roof plane: z <= hi.Z + (yhw - |y - yc|) * tan(slope)
            float fRoof = v.Z - (hi.Z + (yhw - MathF.Abs(v.Y - yc))
                                 * fTan);
            float fBase = fBox(v, lo,
                               new Vector3(hi.X, hi.Y,
                                           hi.Z + yhw * fTan));
            return MathF.Max(fBase, MathF.Min(fRoof, v.Z - lo.Z));
        }

        /// <summary>Cylinder along x with a teardrop top (a 45-degree
        /// wedge above the bore) so a horizontal port prints without
        /// an internal support.</summary>
        public static float fTeardropX(in Vector3 v, float x0, float x1,
                                       float yc, float zc, float r,
                                       float slopeDeg)
        {
            float dy = v.Y - yc;
            float dz = v.Z - zc;
            float fCyl = MathF.Sqrt(dy * dy + dz * dz) - r;
            float fTan = MathF.Tan(slopeDeg * MathF.PI / 180f);
            // wedge: |dy|*tan + dz <= r * (1 + tan) roughly; use the
            // two roof planes through the cylinder's top tangents.
            float fWedge = MathF.Max(dz - r * (1f + 1f / fTan)
                                     + MathF.Abs(dy) / fTan, fCyl);
            float fSec = MathF.Min(fCyl,
                                   MathF.Max(fWedge, dz - r * 2f));
            float fX = MathF.Max(x0 - v.X, v.X - x1);
            return MathF.Max(fSec, fX);
        }

        public static float fUnion(float a, float b)
            => MathF.Min(a, b);
    }

    /// <summary>An implicit built from a delegate, with its bounds.</summary>
    public class BoundedField : IBoundedImplicit
    {
        readonly Func<Vector3, float> m_fn;
        readonly BBox3 m_oBounds;

        public BoundedField(Func<Vector3, float> fn, BBox3 oBounds)
        {
            m_fn = fn;
            m_oBounds = oBounds;
        }

        public float fSignedDistance(in Vector3 vec) => m_fn(vec);
        public BBox3 oBounds => m_oBounds;
    }
}
