//
// PhyHXImport.cs — phyhx-1 contract JSON -> HXParameters.
//
// The design vector is read BY NAME, never by index: a theta wearing
// another family's label is exactly the failure mode rule R3 exists
// for, and an index-based reader would import it happily.
//
// The plate thickness is DERIVED from the pattern basis
// (period_y - spacing_hot - spacing_cold) / 2 rather than carried as
// a second number: one source of truth (report 05 pattern 10).
//

using System;
using System.IO;
using System.Text.Json;

namespace HXDesigner
{
    public static class PhyHXImport
    {
        public static HXParameters FromContractJson(string strPath)
        {
            using JsonDocument doc = JsonDocument.Parse(
                File.ReadAllText(strPath));
            JsonElement root = doc.RootElement;

            JsonElement sch = root.GetProperty("schema");
            string strId = sch.GetProperty("id").GetString();
            if (strId != "phyhx-1")
                throw new ArgumentException(
                    $"schema.id {strId} is not phyhx-1: a consumer must "
                    + "reject what it does not understand");
            var p = new HXParameters
            {
                Family = sch.GetProperty("family").GetString()
            };
            if (p.Family != "plate_fin")
                throw new ArgumentException(
                    $"HXDesigner v0.1 builds plate_fin; got {p.Family}");

            // theta by NAME.
            JsonElement dv = root.GetProperty("design_vector");
            JsonElement names = dv.GetProperty("names");
            JsonElement vals = dv.GetProperty("values");
            float fGet(string strName)
            {
                for (int i = 0; i < names.GetArrayLength(); i++)
                    if (names[i].GetString() == strName)
                        return (float)vals[i].GetDouble();
                throw new ArgumentException(
                    $"design_vector has no {strName}");
            }
            p.PlateSpacingHotMm = 1e3f * fGet("plate_spacing_hot");
            p.PlateSpacingColdMm = 1e3f * fGet("plate_spacing_cold");
            p.FinThicknessMm = 1e3f * fGet("fin_thickness");

            // the pattern block: basis, counts, per-cell targets.
            JsonElement pat = root.GetProperty("core")
                                  .GetProperty("pattern");
            JsonElement basis = pat.GetProperty("basis_vectors_mm");
            p.FinPitchMm = (float)basis[0][0].GetDouble();
            p.StackPeriodMm = (float)basis[1][1].GetDouble();
            p.StripLengthMm = (float)basis[2][2].GetDouble();
            p.PlateThicknessMm = 0.5f * (p.StackPeriodMm
                                         - p.PlateSpacingHotMm
                                         - p.PlateSpacingColdMm);
            JsonElement counts = pat.GetProperty("counts");
            double dCells = counts[0].GetDouble()
                            * counts[1].GetDouble()
                            * counts[2].GetDouble();
            JsonElement aSide = pat.GetProperty("A_side_from_pattern_m2");
            p.AHotPerCellM2 = (float)(aSide.GetProperty("hot")
                                           .GetDouble() / dCells);
            p.AColdPerCellM2 = (float)(aSide.GetProperty("cold")
                                            .GetDouble() / dCells);
            p.VSolidPerCellM3 = (float)(pat
                .GetProperty("V_solid_from_pattern_m3")
                .GetDouble() / dCells);

            JsonElement man = root.GetProperty("manufacturing");
            p.Route = man.GetProperty("route").GetString();
            p.TMinWallMm = (float)man.GetProperty("t_min_wall_mm")
                                     .GetDouble();
            JsonElement vox = man.GetProperty("voxel");
            p.VoxelDevMm = (float)vox.GetProperty("dev_mm").GetDouble();
            p.VoxelPrintMm = (float)vox.GetProperty("print_mm")
                                       .GetDouble();
            p.VoxelSizeMm = p.VoxelDevMm;
            return p;
        }
    }
}
