// contract-block: headers
//
// Headers.cs — the distribution volumes: an open (fin-free) strip at
// both ends of every layer, and one external column per side joining
// that side's layers across the stack. Open-channel distribution is
// the PCHE pattern: the strip reaches every channel of its layer
// without any cross-drilling.
//
// The two sides never share a header space: hot columns live at
// x < 0, cold columns at x > X, and a layer's strip stops one wall
// thickness short of the OTHER side's column. That separation is a
// parametrisation choice - and Sealing.cs then proves it on the
// final solid, because imposing is not verifying.
//
// Printability lives in the shape (report 05 SS3.3): the top strip
// and both column ends carry 45-degree roofs; the bottom strip's
// ceiling is the fin field itself, whose spans are declared bridges
// (ManufacturabilityCheck.cs).
//

using System;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public partial class HXCore
    {
        /// <summary>The two fin-free distributor strips of one layer.</summary>
        float fLayerStrips(in Vector3 v, bool bHot, float yLo,
                           float yHi)
        {
            var p = m_p;
            float X = p.CoreXMm;
            float Z = p.CoreZMm;
            float D = p.DistributorDepthMm;
            float sep = p.PlateThicknessMm;
            float wc = p.ColumnWidthMm;
            float xLo = bHot ? -wc : sep;
            float xHi = bHot ? X - sep : X + wc;

            float d = Sdf.fBox(v,
                new Vector3(xLo, yLo, -D),
                new Vector3(xHi, yHi, 0f));
            d = MathF.Min(d, Sdf.fRoofBox(v,
                new Vector3(xLo, yLo, Z),
                new Vector3(xHi, yHi, Z + D),
                HXParameters.RoofSlopeDeg));
            return d;
        }

        /// <summary>This side's two header columns (inlet end and
        /// outlet end), pitched-roofed along x.</summary>
        float fHeaderColumns(in Vector3 v, bool bHot)
        {
            var p = m_p;
            float X = p.CoreXMm;
            float Z = p.CoreZMm;
            float D = p.DistributorDepthMm;
            float sep = p.PlateThicknessMm;
            float wc = p.ColumnWidthMm;
            (float yFirst, _) = LayerY(bHot, 0);
            (_, float yLast) = LayerY(bHot, p.PatchPeriods - 1);
            float cxLo = bHot ? -wc : X + sep;
            float cxHi = bHot ? -sep : X + wc;

            float d = fRoofBoxAlongX(v,
                new Vector3(cxLo, yFirst, -D),
                new Vector3(cxHi, yLast, 0f));
            d = MathF.Min(d, fRoofBoxAlongX(v,
                new Vector3(cxLo, yFirst, Z),
                new Vector3(cxHi, yLast, Z + D)));
            return d;
        }

        static float fRoofBoxAlongX(in Vector3 v, in Vector3 lo,
                                    in Vector3 hi)
        {
            // fRoofBox pitches along y; swap x and y to pitch along x.
            var vs = new Vector3(v.Y, v.X, v.Z);
            var los = new Vector3(lo.Y, lo.X, lo.Z);
            var his = new Vector3(hi.Y, hi.X, hi.Z);
            return Sdf.fRoofBox(vs, los, his,
                                HXParameters.RoofSlopeDeg);
        }
    }
}
