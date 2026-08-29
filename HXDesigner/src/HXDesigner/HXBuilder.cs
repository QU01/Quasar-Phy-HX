//
// HXBuilder.cs — public entry points (the Build pattern of
// Phy-CC/CT/AT): validate, start PicoGK headless, build, export.
//

using System;
using System.Collections.Generic;
using System.IO;
using PicoGK;

namespace HXDesigner
{
    public static class HXBuilder
    {
        public static string Build(HXParameters p, string strOutDir,
                                   string strFilter = null)
        {
            Prep(p, strOutDir);
            string strOut = Path.GetFullPath(
                Path.Combine(strOutDir, p.OutputName + ".stl"));
            Library.Go(
                p.VoxelSizeMm,
                () => BuildTask(p, strOutDir, strOut, strFilter),
                Path.Combine(strOutDir, "PicoGK.log"),
                true,
                $"HXDesigner — {p.OutputName}");
            if (strFilter == null && !File.Exists(strOut))
                throw new Exception(
                    "the build wrote no STL; see PicoGK.log");
            return strOut;
        }

        static void BuildTask(HXParameters p, string strOutDir,
                              string strOut, string strFilter)
        {
            foreach (MfgFeature f in ManufacturabilityCheck.Run(p))
                if (f.Status != "ok")
                    Library.Log($"[{f.Status}] {f.Name}: "
                                + $"{f.SizeMm:F3} vs {f.MinMm:F3} mm "
                                + f.Note);
            var oCore = new HXCore(p);
            oCore.BuildVoids();
            Voxels voxAssembly = null;
            foreach ((string strName, Func<Voxels> fn)
                     in PartBuilders(oCore))
            {
                if (strFilter != null && !strName.Contains(
                        strFilter,
                        StringComparison.OrdinalIgnoreCase))
                    continue;
                Voxels vox = fn();
                string strPart = Path.Combine(
                    strOutDir, $"{p.OutputName}_{strName}.stl");
                vox.mshAsMesh().SaveToStlFile(strPart);
                vox.CalculateProperties(out float fVol, out _);
                Library.Log($"{strName}: {fVol:F0} mm^3 -> {strPart}");
                voxAssembly = voxAssembly == null
                    ? vox : voxAssembly + vox;
            }
            if (strFilter == null && voxAssembly != null)
                voxAssembly.mshAsMesh().SaveToStlFile(strOut);
        }

        public static
            List<(string, Func<Voxels>)> PartBuilders(HXCore oCore)
            => new List<(string, Func<Voxels>)>
        {
            ("solid", () => oCore.voxSolid()),
            ("hot_void", () => oCore.m_voxHotVoid),
            ("cold_void", () => oCore.m_voxColdVoid),
            ("io_supports", () => oCore.voxIoSupports()),
        };

        public static void BuildSealingReport(HXParameters p,
                                              string strOutDir,
                                              string strPath,
                                              string strSabotage)
        {
            Prep(p, strOutDir);
            Library.Go(
                p.VoxelSizeMm,
                () => ParityReport.WriteSealingJson(
                    new HXCore(p), strPath, strSabotage),
                Path.Combine(strOutDir, "PicoGK.log"),
                true, $"HXDesigner — sealing {p.OutputName}");
        }

        public static void BuildParityReport(HXParameters p,
                                             string strOutDir,
                                             string strPath)
        {
            Prep(p, strOutDir);
            Library.Go(
                p.VoxelSizeMm,
                () => ParityReport.WriteParityJson(
                    new HXCore(p), strPath),
                Path.Combine(strOutDir, "PicoGK.log"),
                true, $"HXDesigner — parity {p.OutputName}");
        }

        public static void BuildInterferenceReport(HXParameters p,
                                                   string strOutDir,
                                                   string strPath)
        {
            Prep(p, strOutDir);
            Library.Go(
                p.VoxelSizeMm,
                () => ParityReport.WriteInterferenceJson(
                    new HXCore(p), strPath),
                Path.Combine(strOutDir, "PicoGK.log"),
                true, $"HXDesigner — interference {p.OutputName}");
        }

        static void Prep(HXParameters p, string strOutDir)
        {
            string strErr = p.Validate();
            if (strErr != null)
                throw new ArgumentException(
                    "invalid parameters: " + strErr);
            Directory.CreateDirectory(strOutDir);
        }
    }
}
