//
// ParityReport.cs — parity between what the thermal model believes
// and what the geometry actually is, BY LOD (report 05 SS5.3), plus
// the report this layer exists to write: the AREA PARITY that F4
// refused. There the CAD measured the boundary of the METAL and the
// closed form was the wetted perimeter of the VOID - a category
// error dressed as a parity. Here the cell is built AS the void
// (pattern 1), so the area of the void's surface, minus the two cut
// caps, IS the wetted area, like for like at last.
//
// --profile-json is pure mathematics (no PicoGK runtime): targets,
// patch bookkeeping and the analytic manufacturability verdicts, so
// a CI without the native runtime still checks the contract wiring.
//

using System;
using System.Collections.Generic;
using System.IO;
using System.Numerics;
using System.Text.Json;
using PicoGK;

namespace HXDesigner
{
    public static class ParityReport
    {
        static readonly JsonSerializerOptions s_oJson =
            new JsonSerializerOptions { WriteIndented = true };

        public static long PatchCells(HXParameters p)
            => (long)p.PatchCells * p.PatchPeriods * p.PatchStrips;

        public static double AHotTargetM2(HXParameters p)
            => p.AHotPerCellM2 * PatchCells(p);

        public static double AColdTargetM2(HXParameters p)
            => p.AColdPerCellM2 * PatchCells(p);

        // ---- pure mathematics: --profile-json ----

        public static string strProfileJson(HXParameters p)
        {
            var doc = new Dictionary<string, object>
            {
                ["family"] = p.Family,
                ["route"] = p.Route,
                ["patch"] = new Dictionary<string, object>
                {
                    ["periods"] = p.PatchPeriods,
                    ["cells"] = p.PatchCells,
                    ["strips"] = p.PatchStrips,
                    ["core_x_mm"] = p.CoreXMm,
                    ["core_y_mm"] = p.CoreYMm,
                    ["core_z_mm"] = p.CoreZMm,
                    ["pattern_cells"] = PatchCells(p),
                },
                ["targets"] = new Dictionary<string, object>
                {
                    ["A_hot_m2"] = AHotTargetM2(p),
                    ["A_cold_m2"] = AColdTargetM2(p),
                    ["V_solid_core_m3"] = p.VSolidPerCellM3
                                          * PatchCells(p),
                },
                ["voxel"] = new Dictionary<string, object>
                {
                    ["active_mm"] = p.VoxelSizeMm,
                    ["dev_mm"] = p.VoxelDevMm,
                    ["print_mm"] = p.VoxelPrintMm,
                    ["sample_step_mm"] = p.SampleStepMm,
                },
                ["manufacturability"] = MfgList(p),
                ["validate"] = p.Validate() ?? "ok",
            };
            return JsonSerializer.Serialize(doc, s_oJson);
        }

        static List<Dictionary<string, object>> MfgList(HXParameters p)
        {
            var lst = new List<Dictionary<string, object>>();
            foreach (MfgFeature f in ManufacturabilityCheck.Run(p))
                lst.Add(new Dictionary<string, object>
                {
                    ["name"] = f.Name, ["size_mm"] = f.SizeMm,
                    ["min_mm"] = f.MinMm, ["status"] = f.Status,
                    ["note"] = f.Note,
                });
            return lst;
        }

        // ---- voxel-side reports (inside Library.Go) ----

        /// <summary>Mesh surface area, split into cut caps (faces on
        /// the z = 0 / z = Z windows with +-z normals) and the rest —
        /// the wetted area.</summary>
        public static (double wetted, double caps) MeshAreaSplit(
            Mesh msh, float zLo, float zHi, float h,
            float xLo = float.NaN, float xHi = float.NaN)
        {
            double dWet = 0.0, dCaps = 0.0;
            bool bXWindow = !float.IsNaN(xLo);
            for (int i = 0; i < msh.nTriangleCount(); i++)
            {
                msh.GetTriangle(i, out Vector3 a, out Vector3 b,
                                out Vector3 c);
                Vector3 n = Vector3.Cross(b - a, c - a);
                double dA = 0.5 * n.Length();
                if (dA <= 0.0) continue;
                Vector3 nn = Vector3.Normalize(n);
                float zc = (a.Z + b.Z + c.Z) / 3f;
                float xc = (a.X + b.X + c.X) / 3f;
                bool bCap = MathF.Abs(nn.Z) > 0.9f
                    && (MathF.Abs(zc - zLo) < 1.5f * h
                        || MathF.Abs(zc - zHi) < 1.5f * h);
                if (bXWindow && MathF.Abs(nn.X) > 0.9f
                    && (MathF.Abs(xc - xLo) < 1.5f * h
                        || MathF.Abs(xc - xHi) < 1.5f * h))
                    bCap = true;
                if (bCap) dCaps += dA;
                else dWet += dA;
            }
            return (dWet, dCaps);
        }

        /// <summary>Volume by mesh divergence — exact for a closed
        /// mesh, the arbiter when native and count disagree.</summary>
        public static double dMeshVolume(Mesh msh)
        {
            double dV = 0.0;
            for (int i = 0; i < msh.nTriangleCount(); i++)
            {
                msh.GetTriangle(i, out Vector3 a, out Vector3 b,
                                out Vector3 c);
                dV += Vector3.Dot(a, Vector3.Cross(b, c)) / 6.0;
            }
            return Math.Abs(dV);
        }

        public static void WriteParityJson(HXCore oCore,
                                           string strPath)
        {
            HXParameters p = oCore.P;
            float h = Library.oLibrary().fVoxelSize;
            if (oCore.m_voxHotVoid == null)
                oCore.BuildVoids();

            var doc = new Dictionary<string, object>
            {
                ["voxel_mm"] = h,
            };

            // The F4 debt: void-surface area vs the analytic target,
            // like for like, per side. And the symmetric-separation
            // audit: how much area the mutual subtraction shaved.
            foreach ((string strSide, Voxels voxRaw, Voxels voxSep,
                      double dTarget) in new[]
            {
                ("hot", oCore.m_voxHotRaw, oCore.m_voxHotVoid,
                 AHotTargetM2(p)),
                ("cold", oCore.m_voxColdRaw, oCore.m_voxColdVoid,
                 AColdTargetM2(p)),
            })
            {
                Voxels voxCoreSep = oCore.voxCoreWindow(voxSep);
                Voxels voxCoreRaw = oCore.voxCoreWindow(voxRaw);
                (double dWet, double dCaps) = MeshAreaSplit(
                    voxCoreSep.mshAsMesh(), 0f, p.CoreZMm, h);
                (double dWetRaw, _) = MeshAreaSplit(
                    voxCoreRaw.mshAsMesh(), 0f, p.CoreZMm, h);
                double dWetM2 = dWet * 1e-6;
                // interior window: the pattern's own yardstick. The
                // full window carries the patch edge belt (suppressed
                // border half-channels expose extra wall faces) and
                // that belt is a property of the DEMO PATCH, not of
                // the pattern: measured +11 % full vs the interior.
                double dWetIntM2 = double.NaN;
                long nIntCells = oCore.InteriorPatternCells();
                if (nIntCells > 0)
                {
                    Voxels voxIntV = oCore.voxCoreWindowInterior(
                        voxSep);
                    (double dWi, _) = MeshAreaSplit(
                        voxIntV.mshAsMesh(), p.StripLengthMm,
                        p.CoreZMm - p.StripLengthMm, h,
                        p.FinPitchMm, p.CoreXMm - p.FinPitchMm);
                    dWetIntM2 = dWi * 1e-6;
                }
                doc[strSide] = new Dictionary<string, object>
                {
                    ["area_void_m2"] = dWetM2,
                    ["area_caps_m2"] = dCaps * 1e-6,
                    ["area_target_m2"] = dTarget,
                    ["area_err"] = dWetM2 / dTarget - 1.0,
                    ["area_shave_frac"] = Math.Abs(
                        dWet / Math.Max(dWetRaw, 1e-30) - 1.0),
                    // no native fluid volume here: after voxTrim (a
                    // boolean) the native volume over-counts deep
                    // interiors - measured, see Sealing.cs header.
                };
                if (!double.IsNaN(dWetIntM2))
                {
                    var d2 = (Dictionary<string, object>) doc[strSide];
                    d2["area_interior_m2"] = dWetIntM2;
                    d2["area_interior_target_m2"] = dTarget
                        / PatchCells(p) * nIntCells;
                    d2["area_interior_err"] = dWetIntM2
                        / (dTarget / PatchCells(p) * nIntCells) - 1.0;
                }
            }

            // Pattern relation: solid volume of the core window vs
            // counts x per-cell solid volume (+-2 %, edge effects
            // published separately by being the residual).
            Voxels voxSolid = oCore.voxSolid(bWithPrintFeatures: false);
            Voxels voxSolidCore = oCore.voxCoreWindow(voxSolid);
            // the solid is a THIN field (plates and fins, all inside
            // the narrow band), so the NATIVE volume is the right
            // instrument here: counting voxel centres on a 1.5-voxel
            // fin overstates it by ~h/t per face (measured +18 %),
            // while the sub-voxel native integration of an in-band
            // field is exact. Deep-interior fields are the opposite
            // case (Sealing.cs header, finding 2).
            voxSolidCore.CalculateProperties(out float fVSolid, out _);
            double dVTarget = p.VSolidPerCellM3 * PatchCells(p) * 1e9;
            doc["pattern_relation"] = new Dictionary<string, object>
            {
                ["V_solid_core_mm3"] = fVSolid,
                ["V_target_mm3"] = dVTarget,
                ["err"] = fVSolid / dVTarget - 1.0,
                ["note"] = "full window: carries the patch edge belt "
                           + "(a declared edge effect, not a defect)",
            };
            long nInt = oCore.InteriorPatternCells();
            if (nInt > 0)
            {
                Voxels voxInt = oCore.voxCoreWindowInterior(voxSolid);
                voxInt.CalculateProperties(out float fVInt, out _);
                double dVMesh = dMeshVolume(voxInt.mshAsMesh());
                double dVIntTarget = p.VSolidPerCellM3 * nInt * 1e9;
                doc["pattern_relation_interior"]
                    = new Dictionary<string, object>
                {
                    ["V_solid_native_mm3"] = fVInt,
                    ["V_solid_mesh_mm3"] = dVMesh,
                    ["V_target_mm3"] = dVIntTarget,
                    ["cells"] = nInt,
                    ["err"] = dVMesh / dVIntTarget - 1.0,
                    ["err_native"] = fVInt / dVIntTarget - 1.0,
                };
            }

            File.WriteAllText(strPath,
                              JsonSerializer.Serialize(doc, s_oJson));
        }

        public static void WriteSealingJson(HXCore oCore,
                                            string strPath,
                                            string strSabotage)
        {
            if (oCore.m_voxHotVoid == null)
                oCore.BuildVoids();
            Voxels voxSolid = oCore.voxSolid(
                bWithPrintFeatures: true, strSabotage: strSabotage);
            SealingResult r = Sealing.Run(oCore, voxSolid);
            WriteSealingResult(r, strPath, strSabotage);
        }

        public static void WriteSealingResult(SealingResult r,
                                              string strPath,
                                              string strSabotage)
        {
            var doc = new Dictionary<string, object>
            {
                ["sabotage"] = strSabotage ?? "none",
                ["reader"] = r.ReaderMode,
                ["S1"] = new Dictionary<string, object>
                {
                    ["pass"] = r.S1Pass,
                    ["overlap_voxels"] = r.S1OverlapVoxels
                },
                ["S2"] = new Dictionary<string, object>
                {
                    ["pass"] = r.S2Pass,
                    ["internal_components"] = r.S2Components,
                    ["detail"] = r.S2Detail
                },
                ["S3"] = new Dictionary<string, object>
                {
                    ["pass"] = r.S3Pass, ["min_mm"] = r.S3MinMm,
                    ["area_at_risk_mm2"] = r.S3AreaAtRiskMm2
                },
                ["S4"] = new Dictionary<string, object>
                {
                    ["pass"] = r.S4Pass,
                    ["trapped_mm3"] = r.S4TrappedMm3
                },
                ["S5"] = new Dictionary<string, object>
                {
                    ["pass"] = r.S5Pass,
                    ["trapped_fraction"] = r.S5TrappedFraction,
                    ["orphan_pockets"] = r.S5OrphanPockets,
                    ["d_min_mm"] = r.S5DMinMm,
                    ["d_eff_mm"] = r.S5DEffMm,
                    ["d_min_mark"] = "[?] report 05 SS5.2: 10*d90 "
                        + "with a 1.0 mm practical floor; anchor "
                        + "against CT of the first printed piece"
                },
                ["all_pass"] = r.AllPass,
            };
            File.WriteAllText(strPath,
                              JsonSerializer.Serialize(doc, s_oJson));
        }

        public static void WriteInterferenceJson(HXCore oCore,
                                                 string strPath)
        {
            HXParameters p = oCore.P;
            float h = Library.oLibrary().fVoxelSize;
            if (oCore.m_voxHotVoid == null)
                oCore.BuildVoids();
            Voxels voxFluid = oCore.m_voxHotVoid + oCore.m_voxColdVoid;
            var lst = new List<Dictionary<string, object>>();
            foreach ((string strName, Voxels voxFeat) in new[]
            {
                ("io_supports", oCore.voxIoSupports()),
                ("print_web", oCore.voxPrintWeb(
                    oCore.voxSolid(bWithPrintFeatures: false))),
            })
            {
                Voxels voxHit = voxFeat.voxDuplicate();
                voxHit.BoolIntersect(voxFluid);
                voxHit.CalculateProperties(out float fVol, out _);
                lst.Add(new Dictionary<string, object>
                {
                    ["pair"] = strName + " x fluid",
                    ["overlap_mm3"] = fVol,
                    ["pass"] = fVol <= h * h * h,
                });
            }
            File.WriteAllText(strPath, JsonSerializer.Serialize(
                new Dictionary<string, object> { ["pairs"] = lst },
                s_oJson));
        }
    }
}
