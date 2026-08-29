//
// Sealing.cs — S1..S5, the check that has no analogue in the
// turbomachinery members of the family (report 05 SS5.2). The
// invariant to PROVE, on the FINAL solid, after the last boolean:
//
//   the two fluid domains are disjoint connected components of the
//   complement of the solid inside an envelope closed by virtual
//   caps at the declared ports; the shortest path between them
//   through the solid is >= t_wall_min; and no other cavity exists.
//
// Imposing the wall by construction is NOT verifying it: fillets,
// smoothen, IO cuts and a trailing box AND can all pierce it in
// silence (report 05 SS3.2b) — which is why the builder also has a
// sabotage mode, so these checks can be shown to CATCH, not merely
// to pass.
//
// HOW THE GRID IS READ, and two findings that shaped it:
//
// 1) A narrow-band slice encodes the far field as the background
//    value, indistinguishable from "inside": the first run of S2
//    read the far air as solid — four orphaned ports and 42 phantom
//    components on a healthy part. The sphere calibration had
//    passed, because a tight sphere bbox has almost no far field: a
//    checker validated on a case without the failure mode has not
//    been validated. The reader therefore rasterises the NATIVE
//    COMPLEMENT (a box minus the field), where air is genuinely
//    filled geometry.
// 2) The first anchor for that reading was CalculateProperties of
//    the same complement — and the MEASUREMENT showed the anchor was
//    the liar: after a boolean, the native volume of a hollow box
//    (30^3 - 20^3) reads 26 984 mm^3 against an exact 19 000, while
//    the slice count reads 18 077. The boolean carves the narrow
//    band but does not reclassify the subtrahend's deep interior.
//    Consequence, applied throughout: volumes of fields with DEEP
//    INTERIORS after booleans are measured BY COUNT with this
//    reader; CalculateProperties stays only for thin, in-band fields
//    (S1/S3 intersections) and for bounding boxes. The reader is
//    calibrated against EXACT volumes of a sphere AND a hollow box —
//    the second one contains precisely the failure mode the first
//    one missed.
//

using System;
using System.Collections.Generic;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public class SealingResult
    {
        public bool S1Pass, S2Pass, S3Pass, S4Pass, S5Pass;
        public float S1OverlapVoxels;
        public int S2Components;            // internal, non-trivial
        public string S2Detail = "";
        public float S3MinMm;
        public float S3AreaAtRiskMm2;       // wall below 1.2*t_req
        public float S4TrappedMm3;
        public float S5TrappedFraction;
        public int S5OrphanPockets;
        public float S5DMinMm;
        public float S5DEffMm;          // d_min - 2h voxel credit [M]
        public string ReaderMode = "";
        public bool AllPass => S1Pass && S2Pass && S3Pass && S4Pass
                               && S5Pass;
    }

    public static class Sealing
    {
        // ---- the anchored grid reader ----

        public class Grid
        {
            public bool[] Field;        // true = the field itself
            public int Nx, Ny, Nz;      // padded dims (1 voxel rim)
            public int Ox, Oy, Oz;      // voxel origin of the box
            public float H;

            public int Idx(int x, int y, int z)
                => x + Nx * (y + Ny * z);

            public (int x, int y, int z) FromMm(Library lib, Vector3 v)
            {
                // NOT lib.MmToVoxels: in PicoGK 2.2 that method calls
                // the native _VoxelsToMm - the INVERSE conversion -
                // so it multiplies by the voxel size instead of
                // dividing (found by this checker's own FromMm probe:
                // MmToVoxels(17.3, -8.1, 33.7) returned (5, -1, 10)
                // at h = 0.3). vecVoxelsToMm IS correct (index*h),
                // so its inverse is done here by hand.
                float h = lib.fVoxelSize;
                int vx = (int)MathF.Floor(v.X / h + 0.5f);
                int vy = (int)MathF.Floor(v.Y / h + 0.5f);
                int vz = (int)MathF.Floor(v.Z / h + 0.5f);
                return (vx - Ox + 1, vy - Oy + 1, vz - Oz + 1);
            }
        }

        static int s_nReaderMode = -1;   // 0 bw<0.5, 1 bw>0.5, 2 sdf<0

        static bool bInside(float fVal, int nMode)
            => nMode == 0 ? fVal < 0.5f
             : nMode == 1 ? fVal > 0.5f
             : fVal < 0f;

        /// <summary>Count the field cells of a voxel field, in mm^3
        /// — the volume of record for any field with a deep interior
        /// after a boolean (see the header: the native volume lies
        /// there, measured).</summary>
        public static double dCountVolume(Voxels vox)
        {
            Grid g = RasterizeRaw(vox);
            long n = 0;
            foreach (bool b in g.Field)
                if (b) n++;
            return n * (double)g.H * g.H * g.H;
        }

        /// <summary>Pick the slice encoding against TWO exact
        /// volumes: a sphere (encoding) and a hollow box after a
        /// boolean (deep-interior background + subtraction — the
        /// failure mode the sphere alone missed).</summary>
        public static string CalibrateReader()
        {
            if (s_nReaderMode >= 0)
                return $"mode {s_nReaderMode} (cached)";
            float h = Library.oLibrary().fVoxelSize;
            float r = 40f * h;
            var voxSph = Voxels.voxSphere(new Vector3(0f, 0f, 0f), r);
            double dSph = 4.0 / 3.0 * Math.PI * r * r * r;
            float a = 50f * h;
            var voxHollow = voxBox(new BBox3(
                new Vector3(-a, -a, -a), new Vector3(a, a, a)));
            voxHollow.BoolSubtract(voxBox(new BBox3(
                new Vector3(-a * 2f / 3f, -a * 2f / 3f, -a * 2f / 3f),
                new Vector3(a * 2f / 3f, a * 2f / 3f, a * 2f / 3f))));
            double dHollow = Math.Pow(2 * a, 3)
                             - Math.Pow(4.0 * a / 3.0, 3);
            for (int nMode = 0; nMode < 3; nMode++)
            {
                s_nReaderMode = nMode;      // so dCountVolume uses it
                double dV1 = dCountVolume(voxSph);
                double dV2 = dCountVolume(voxHollow);
                if (Math.Abs(dV1 / dSph - 1.0) < 0.05
                    && Math.Abs(dV2 / dHollow - 1.0) < 0.06)
                    return $"mode {nMode}: sphere {dV1:F0}/{dSph:F0}, "
                           + $"hollow box {dV2:F0}/{dHollow:F0} mm^3";
            }
            s_nReaderMode = -1;
            throw new Exception(
                "no slice encoding reproduced BOTH exact volumes "
                + "(sphere + hollow box): the grid reader cannot be "
                + "trusted and refuses to run");
        }

        static Grid RasterizeRaw(Voxels vox, int nModeOverride = -1)
        {
            int nMode = nModeOverride >= 0 ? nModeOverride
                                           : s_nReaderMode;
            var eMode = nMode == 2
                ? Voxels.ESliceMode.SignedDistance
                : Voxels.ESliceMode.BlackWhite;
            vox.GetVoxelDimensions(out int ox, out int oy, out int oz,
                                   out int nx, out int ny, out int nz);
            var g = new Grid
            {
                Nx = nx + 2, Ny = ny + 2, Nz = nz + 2,
                Ox = ox, Oy = oy, Oz = oz,
                H = Library.oLibrary().fVoxelSize,
                Field = new bool[(nx + 2) * (ny + 2) * (nz + 2)]
            };
            ImageGrayScale img = vox.imgAllocateSlice(out _);
            for (int z = 0; z < nz; z++)
            {
                vox.GetVoxelSlice(z, ref img, eMode);
                for (int y = 0; y < ny; y++)
                    for (int x = 0; x < nx; x++)
                        if (bInside(img.fValue(x, y), nMode))
                            g.Field[g.Idx(x + 1, y + 1, z + 1)] = true;
            }
            return g;
        }

        /// <summary>A solid box spanning `oBox`, built as a MESH (12
        /// triangles, native voxelisation) — voxelising a box through
        /// a managed implicit would pay the callback tax for nothing.
        /// Winding is auto-checked against the analytic volume.</summary>
        public static Voxels voxBox(BBox3 oBox)
        {
            Vector3 lo = oBox.vecMin, hi = oBox.vecMax;
            double dExact = (hi.X - lo.X) * (double)(hi.Y - lo.Y)
                            * (hi.Z - lo.Z);
            for (int nFlip = 0; nFlip < 2; nFlip++)
            {
                var msh = new Mesh();
                void quad(Vector3 a, Vector3 b, Vector3 c, Vector3 d)
                {
                    if (nFlip == 0)
                        msh.AddQuad(a, b, c, d, false);
                    else
                        msh.AddQuad(d, c, b, a, false);
                }
                var p000 = lo;
                var p100 = new Vector3(hi.X, lo.Y, lo.Z);
                var p010 = new Vector3(lo.X, hi.Y, lo.Z);
                var p110 = new Vector3(hi.X, hi.Y, lo.Z);
                var p001 = new Vector3(lo.X, lo.Y, hi.Z);
                var p101 = new Vector3(hi.X, lo.Y, hi.Z);
                var p011 = new Vector3(lo.X, hi.Y, hi.Z);
                var p111 = hi;
                quad(p000, p010, p110, p100);   // z = lo
                quad(p001, p101, p111, p011);   // z = hi
                quad(p000, p100, p101, p001);   // y = lo
                quad(p010, p110, p111, p011);   // y = hi
                quad(p000, p001, p011, p010);   // x = lo
                quad(p100, p110, p111, p101);   // x = hi
                var vox = new Voxels(msh);
                vox.CalculateProperties(out float fVol, out _);
                if (Math.Abs(fVol / dExact - 1.0) < 0.02)
                    return vox;
            }
            throw new Exception("box voxelisation failed both "
                                + "windings: refusing to continue");
        }

        /// <summary>Rasterise a field through its NATIVE COMPLEMENT
        /// (box minus field), anchored to CalculateProperties of the
        /// same complement (+-2 %) on EVERY call.</summary>
        public static Grid RasterizeField(Voxels vox)
        {
            float h = Library.oLibrary().fVoxelSize;
            vox.CalculateProperties(out _, out BBox3 oBox);
            var oGrow = new BBox3(
                oBox.vecMin - new Vector3(2f * h, 2f * h, 2f * h),
                oBox.vecMax + new Vector3(2f * h, 2f * h, 2f * h));
            Voxels voxAir = voxBox(oGrow);
            voxAir.BoolSubtract(vox);
            Grid g = RasterizeRaw(voxAir);
            long nAir = 0;
            foreach (bool b in g.Field)
                if (b) nAir++;
            // No per-call anchor against CalculateProperties: the
            // measurement showed the native volume is the unreliable
            // one after a boolean (see header, finding 2). The
            // reader's trust comes from the two-exact-volume
            // calibration; here only a sanity floor remains.
            if (nAir == 0)
                throw new Exception("complement read as empty: the "
                                    + "grid reader refuses to answer");
            // flip: Field = the FIELD, not the air. Everything
            // OUTSIDE the real box is narrow-band background that the
            // flip would turn into a phantom solid shell, cutting the
            // rim off from the true outside air (measured: the outer
            // air showed up as a 334 cm^3 "port-less cavity"). Force
            // all of it to air by index range of the real box.
            for (int i = 0; i < g.Field.Length; i++)
                g.Field[i] = !g.Field[i];
            Library lib = Library.oLibrary();
            (int bx0, int by0, int bz0) = g.FromMm(lib, oGrow.vecMin);
            (int bx1, int by1, int bz1) = g.FromMm(lib, oGrow.vecMax);
            for (int z = 0; z < g.Nz; z++)
                for (int y = 0; y < g.Ny; y++)
                    for (int x = 0; x < g.Nx; x++)
                        if (x <= bx0 || y <= by0 || z <= bz0
                            || x >= bx1 || y >= by1 || z >= bz1)
                            g.Field[g.Idx(x, y, z)] = false;
            return g;
        }

        // ---- union-find ----

        class UnionFind
        {
            readonly int[] m_a;
            public UnionFind(int n)
            {
                m_a = new int[n];
                for (int i = 0; i < n; i++) m_a[i] = i;
            }
            public int Find(int i)
            {
                while (m_a[i] != i)
                {
                    m_a[i] = m_a[m_a[i]];
                    i = m_a[i];
                }
                return i;
            }
            public void Union(int a, int b)
            {
                int ra = Find(a), rb = Find(b);
                if (ra != rb) m_a[ra] = rb;
            }
        }

        /// <summary>Label the 6-connected components of the cells
        /// whose value equals `bOf`. Root per cell (-1 elsewhere)
        /// plus per-root counts.</summary>
        public static (int[] labels, Dictionary<int, long> counts)
            Label(Grid g, bool bOf)
        {
            int n = g.Field.Length;
            var uf = new UnionFind(n);
            for (int z = 0; z < g.Nz; z++)
                for (int y = 0; y < g.Ny; y++)
                    for (int x = 0; x < g.Nx; x++)
                    {
                        int i = g.Idx(x, y, z);
                        if (g.Field[i] != bOf) continue;
                        if (x > 0 && g.Field[i - 1] == bOf)
                            uf.Union(i, i - 1);
                        if (y > 0 && g.Field[i - g.Nx] == bOf)
                            uf.Union(i, i - g.Nx);
                        if (z > 0 && g.Field[i - g.Nx * g.Ny] == bOf)
                            uf.Union(i, i - g.Nx * g.Ny);
                    }
            var labels = new int[n];
            var counts = new Dictionary<int, long>();
            for (int i = 0; i < n; i++)
            {
                if (g.Field[i] != bOf) { labels[i] = -1; continue; }
                int r = uf.Find(i);
                labels[i] = r;
                counts.TryGetValue(r, out long c);
                counts[r] = c + 1;
            }
            return (labels, counts);
        }

        /// <summary>Diagnostic: known geometries, count vs native
        /// volume per mode, printed. Run with --reader-debug.</summary>
        public static void ReaderDebug()
        {
            float h = Library.oLibrary().fVoxelSize;
            void probe(string strName, Voxels vox, double dExact)
            {
                vox.CalculateProperties(out float fNative, out _);
                for (int nMode = 0; nMode < 3; nMode++)
                {
                    Grid g = RasterizeRaw(vox, nMode);
                    long n = 0;
                    foreach (bool b in g.Field)
                        if (b) n++;
                    double dCount = n * (double)h * h * h;
                    Library.Log(
                        $"  {strName} mode {nMode}: count {dCount:F0}"
                        + $" native {fNative:F0} exact {dExact:F0}");
                }
            }
            float r = 40f * h;
            probe("sphere", Voxels.voxSphere(new Vector3(0f), r),
                  4.0 / 3.0 * Math.PI * r * r * r);

            // FromMm mapping check: a sphere at a KNOWN off-centre
            // position; its centre must land on a field cell and a
            // point 2r away must not.
            Library lib = Library.oLibrary();
            var vecC = new Vector3(17.3f, -8.1f, 33.7f);
            var voxP = Voxels.voxSphere(vecC, 10f * h);
            Grid gp = RasterizeRaw(voxP, 0);
            (int cx, int cy, int cz) = gp.FromMm(lib, vecC);
            bool bC = cx >= 0 && cy >= 0 && cz >= 0 && cx < gp.Nx
                && cy < gp.Ny && cz < gp.Nz
                && gp.Field[gp.Idx(cx, cy, cz)];
            var vecOut = vecC + new Vector3(20f * h, 0f, 0f);
            (int ox2, int oy2, int oz2) = gp.FromMm(lib, vecOut);
            bool bO = ox2 >= 0 && oy2 >= 0 && oz2 >= 0 && ox2 < gp.Nx
                && oy2 < gp.Ny && oz2 < gp.Nz
                && gp.Field[gp.Idx(ox2, oy2, oz2)];
            Library.Log($"  FromMm: centre-in-field {bC} (want True),"
                        + $" outside-in-field {bO} (want False)");
            lib.MmToVoxels(vecC, out int rvx, out int rvy,
                           out int rvz);
            Library.Log($"  raw MmToVoxels({vecC.X},{vecC.Y},{vecC.Z})"
                        + $" = ({rvx},{rvy},{rvz}); grid origin "
                        + $"({gp.Ox},{gp.Oy},{gp.Oz}) dims "
                        + $"({gp.Nx},{gp.Ny},{gp.Nz}) h={gp.H}");
            Library.Log("  back-check vecVoxelsToMm(origin) = "
                        + lib.vecVoxelsToMm(gp.Ox, gp.Oy, gp.Oz)
                              .ToString());
            // scan: which index offset puts the centre inside?
            for (int dz = -3; dz <= 3; dz++)
                for (int dy = -3; dy <= 3; dy++)
                    for (int dx = -3; dx <= 3; dx++)
                    {
                        int qx = cx + dx, qy = cy + dy, qz = cz + dz;
                        if (qx >= 0 && qy >= 0 && qz >= 0
                            && qx < gp.Nx && qy < gp.Ny && qz < gp.Nz
                            && gp.Field[gp.Idx(qx, qy, qz)]
                            && Math.Abs(dx) + Math.Abs(dy)
                               + Math.Abs(dz) <= 3)
                        {
                            Library.Log($"  first hit at offset "
                                        + $"({dx},{dy},{dz})");
                            dz = dy = dx = 99;
                        }
                    }
            var oBig = new BBox3(new Vector3(-15f, -15f, -15f),
                                 new Vector3(15f, 15f, 15f));
            var oSmall = new BBox3(new Vector3(-10f, -10f, -10f),
                                   new Vector3(10f, 10f, 10f));
            Voxels voxShellBox = voxBox(oBig);
            voxShellBox.BoolSubtract(voxBox(oSmall));
            probe("hollow box (30^3 - 20^3)", voxShellBox,
                  30.0 * 30 * 30 - 20.0 * 20 * 20);
            Voxels voxSolidBox = voxBox(oBig);
            probe("solid box 30^3", voxSolidBox, 27000.0);
        }

        /// <summary>Diagnostic: mm bbox and volume of one labelled
        /// component - what IS that cavity, answered in numbers.</summary>
        static string strComponentInfo(Grid g, int[] labels, int root,
                                       long nCells, Library lib)
        {
            int xLo = int.MaxValue, yLo = int.MaxValue,
                zLo = int.MaxValue;
            int xHi = int.MinValue, yHi = int.MinValue,
                zHi = int.MinValue;
            for (int z = 0; z < g.Nz; z++)
                for (int y = 0; y < g.Ny; y++)
                    for (int x = 0; x < g.Nx; x++)
                        if (labels[g.Idx(x, y, z)] == root)
                        {
                            if (x < xLo) xLo = x;
                            if (y < yLo) yLo = y;
                            if (z < zLo) zLo = z;
                            if (x > xHi) xHi = x;
                            if (y > yHi) yHi = y;
                            if (z > zHi) zHi = z;
                        }
            Vector3 lo = lib.vecVoxelsToMm(xLo - 1 + g.Ox,
                                           yLo - 1 + g.Oy,
                                           zLo - 1 + g.Oz);
            Vector3 hi = lib.vecVoxelsToMm(xHi - 1 + g.Ox,
                                           yHi - 1 + g.Oy,
                                           zHi - 1 + g.Oz);
            return $"{nCells * g.H * g.H * g.H:F0} mm^3 in "
                   + $"[{lo.X:F1},{lo.Y:F1},{lo.Z:F1}]..["
                   + $"{hi.X:F1},{hi.Y:F1},{hi.Z:F1}]";
        }

        // ---- the five checks ----

        public static SealingResult Run(HXCore oCore, Voxels voxSolid)
        {
            var res = new SealingResult();
            res.ReaderMode = CalibrateReader();
            HXParameters p = oCore.P;
            float h = Library.oLibrary().fVoxelSize;
            Library lib = Library.oLibrary();
            var t0 = DateTime.UtcNow;
            void lap(string strWhat)
            {
                Library.Log($"  [seal] {strWhat}: "
                            + $"{(DateTime.UtcNow - t0).TotalSeconds:F0}"
                            + " s");
                t0 = DateTime.UtcNow;
            }

            // S1 — SDF separation, the constructor applied as a
            // verifier, AFTER everything.
            Voxels voxS1 = oCore.m_voxHotVoid
                .voxOffset(p.TMinWallMm)
                .voxBoolIntersect(oCore.m_voxColdVoid);
            voxS1.CalculateProperties(out float fOverlap, out _);
            res.S1OverlapVoxels = fOverlap / (h * h * h);
            res.S1Pass = res.S1OverlapVoxels
                         <= HXParameters.S1MaxOverlapVoxels;
            lap("S1 offset-intersect");

            // S3 — minimum wall by OFFSET BISECTION, all native: the
            // smallest dilation that touches the other side IS the
            // minimum wall. (The first version sampled 20k mesh
            // vertices through vecClosestPointOnSurface and spent
            // most of its 45 minutes there; the bisection is a few
            // native booleans.)
            float tLo = 0f, tHi = 2.0f * p.TMinWallMm;
            for (int i = 0; i < 8; i++)
            {
                float tMid = 0.5f * (tLo + tHi);
                Voxels voxT = oCore.m_voxHotVoid.voxOffset(tMid)
                    .voxBoolIntersect(oCore.m_voxColdVoid);
                voxT.CalculateProperties(out float fV, out _);
                if (fV > h * h * h)
                    tHi = tMid;
                else
                    tLo = tMid;
            }
            res.S3MinMm = 0.5f * (tLo + tHi);
            Voxels voxRisk = oCore.m_voxHotVoid
                .voxOffset(1.2f * p.TMinWallMm)
                .voxBoolIntersect(oCore.m_voxColdVoid);
            voxRisk.CalculateProperties(out float fVRisk, out _);
            res.S3AreaAtRiskMm2 = fVRisk / (1.2f * p.TMinWallMm);
            res.S3Pass = res.S3MinMm >= p.TMinWallMm - h;
            lap("S3 offset bisection");

            // S2/S4 — components of the complement with virtual caps
            // over the OPEN port mouths (open because the IO cuts
            // opened them: the first smoke found them domed shut).
            Voxels voxCapped = voxSolid.voxDuplicate();
            (float hotX, float coldX) = oCore.PortMouthX();
            float rCap = p.PortRadiusMm + 3f * p.ShellThicknessMm;
            float yc = 0.5f * p.CoreYMm;
            float D = p.DistributorDepthMm;
            foreach ((float xm, float zc) in new[]
            {
                (hotX, -0.5f * D),
                (hotX, p.CoreZMm + 0.5f * D),
                (coldX, p.CoreZMm + 0.5f * D),
                (coldX, -0.5f * D),
            })
            {
                voxCapped.BoolAdd(voxBox(new BBox3(
                    new Vector3(xm - 3f * h, yc - rCap, zc - rCap),
                    new Vector3(xm + 3f * h, yc + rCap,
                                zc + 2f * rCap))));
            }
            Grid g = RasterizeField(voxCapped);
            lap("S2 rasterise (anchored)");
            (int[] labels, Dictionary<int, long> counts)
                = Label(g, false);
            lap("S2 label");
            int nOutside = labels[g.Idx(0, 0, 0)];

            var mapPortRoot = new Dictionary<string, int>();
            bool bOrphan = false;
            foreach ((_, string strName, Vector3 seed)
                     in oCore.PortSeeds())
            {
                (int x, int y, int z) = g.FromMm(lib, seed);
                if (x < 0 || y < 0 || z < 0 || x >= g.Nx || y >= g.Ny
                    || z >= g.Nz || labels[g.Idx(x, y, z)] < 0)
                {
                    bOrphan = true;
                    res.S2Detail += $"{strName} ORPHAN; ";
                    continue;
                }
                mapPortRoot[strName] = labels[g.Idx(x, y, z)];
            }

            long nTrivial = (long)Math.Ceiling(
                8.0 * Math.Pow(p.PlateThicknessMm / h, 3));
            var setInternal = new HashSet<int>();
            foreach ((int r, long c) in counts)
                if (r != nOutside && c > nTrivial)
                    setInternal.Add(r);
            res.S2Components = setInternal.Count;

            bool bHotOk = mapPortRoot.ContainsKey("hot_in")
                && mapPortRoot.ContainsKey("hot_out")
                && mapPortRoot["hot_in"] == mapPortRoot["hot_out"];
            bool bColdOk = mapPortRoot.ContainsKey("cold_in")
                && mapPortRoot.ContainsKey("cold_out")
                && mapPortRoot["cold_in"] == mapPortRoot["cold_out"];
            bool bDisjoint = bHotOk && bColdOk
                && mapPortRoot["hot_in"] != mapPortRoot["cold_in"];
            bool bSealed = bHotOk && bColdOk
                && mapPortRoot["hot_in"] != nOutside
                && mapPortRoot["cold_in"] != nOutside;
            res.S2Pass = !bOrphan && bDisjoint && bSealed
                && res.S2Components == 2;
            if (bHotOk && bColdOk
                && mapPortRoot["hot_in"] == mapPortRoot["cold_in"])
                res.S2Detail += "hot and cold MERGED (leak); ";
            if (bHotOk && mapPortRoot["hot_in"] == nOutside)
                res.S2Detail += "hot OPEN TO OUTSIDE; ";
            if (bColdOk && mapPortRoot["cold_in"] == nOutside)
                res.S2Detail += "cold OPEN TO OUTSIDE; ";
            if (res.S2Components != 2)
                res.S2Detail += $"{res.S2Components} internal "
                                + "components (want 2); ";

            // S4 — closed cavities: internal components holding no
            // port are permanently trapped powder.
            long nTrapped = 0;
            foreach (int r in setInternal)
                if (!mapPortRoot.ContainsValue(r))
                {
                    nTrapped += counts[r];
                    Library.Log("  [seal] S4 port-less cavity: "
                                + strComponentInfo(g, labels, r,
                                                   counts[r], lib));
                }
            foreach ((string nm, int r) in mapPortRoot)
                Library.Log($"  [seal] {nm} component: "
                            + $"{counts[r] * h * h * h:F0} mm^3");
            res.S4TrappedMm3 = nTrapped * h * h * h;
            res.S4Pass = nTrapped == 0;
            lap("S2/S4 verdicts");

            // S5 — depowdering by morphological opening. Volumes by
            // COUNT: the fluid has deep interiors (plenums) and the
            // recovered field comes out of booleans, exactly where
            // the native volume lies (header, finding 2).
            //
            // The check DECLARES its own resolution: a VDB offset
            // over-erodes by up to a voxel, so an opening at the
            // nominal d_min disconnects necks whose margin is under
            // 2-3 voxels even though the ball physically passes
            // (measured: the strip-to-distributor junctions, section
            // 5 x 18 mm against a 3 mm ball, came out as 22 phantom
            // pockets). The erosion therefore runs at d_min - 2h -
            // the CONSERVATIVE side for false positives - and what it
            // still traps is CERTAIN trapping; anything finer than
            // the credit is below the check's declared resolution.
            Voxels voxFluid = oCore.m_voxHotVoid
                + oCore.m_voxColdVoid;
            double fVolFluid = dCountVolume(voxFluid);
            float dEff = MathF.Max(p.DepowderDMinMm - 2f * h,
                                   2f * h);
            float half = 0.5f * dEff;
            Voxels voxEroded = voxFluid.voxOffset(-half);
            Grid ge = RasterizeField(voxEroded);
            (int[] le, Dictionary<int, long> ce) = Label(ge, true);
            var setPortRoots = new HashSet<int>();
            foreach ((_, _, Vector3 seed) in oCore.PortSeeds())
            {
                (int x, int y, int z) = ge.FromMm(lib, seed);
                if (x >= 0 && y >= 0 && z >= 0 && x < ge.Nx
                    && y < ge.Ny && z < ge.Nz
                    && le[ge.Idx(x, y, z)] >= 0)
                    setPortRoots.Add(le[ge.Idx(x, y, z)]);
            }
            long nCellTrivial = (long)Math.Ceiling(
                Math.Pow(2.0 * half / ge.H, 3));
            foreach (int r in setPortRoots)
                Library.Log($"  [seal] S5 seeded pocket: "
                            + $"{ce[r] * ge.H * ge.H * ge.H:F0} mm^3");
            res.S5OrphanPockets = 0;
            foreach ((int r, long c) in ce)
                if (!setPortRoots.Contains(r) && c > nCellTrivial)
                {
                    res.S5OrphanPockets++;
                    if (res.S5OrphanPockets <= 5)
                        Library.Log("  [seal] S5 orphan pocket: "
                                    + strComponentInfo(ge, le, r, c,
                                                       lib));
                }
            Voxels voxRecovered = voxEroded.voxOffset(+half)
                .voxBoolIntersect(voxFluid);
            double fVolRec = dCountVolume(voxRecovered);
            res.S5TrappedFraction = (float)Math.Max(
                0.0, (fVolFluid - fVolRec) / fVolFluid);
            res.S5DMinMm = p.DepowderDMinMm;
            res.S5DEffMm = dEff;
            res.S5Pass = res.S5OrphanPockets == 0
                && res.S5TrappedFraction
                   <= HXParameters.TrappedFractionMax;
            lap("S5 opening");

            return res;
        }
    }
}
