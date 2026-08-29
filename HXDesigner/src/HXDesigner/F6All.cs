//
// F6All.cs — the whole F6 evidence set in ONE process. PicoGK allows
// one Library.Go per process and the expensive step is voxelising
// the implicit voids (managed callback per voxel), so the voids are
// built ONCE and every report reuses them: the sabotage variants
// only mutate the cheap derived solid.
//

using System;
using System.IO;
using PicoGK;

namespace HXDesigner
{
    public static class F6All
    {
        public static void Run(HXParameters p, string strOutDir)
        {
            string strErr = p.Validate();
            if (strErr != null)
                throw new ArgumentException(
                    "invalid parameters: " + strErr);
            Directory.CreateDirectory(strOutDir);
            Library.Go(
                p.VoxelSizeMm,
                () => Task(p, strOutDir),
                Path.Combine(strOutDir, "PicoGK.log"),
                true, $"HXDesigner — F6 all {p.OutputName}");
        }

        static void Task(HXParameters p, string strOutDir)
        {
            var oCore = new HXCore(p);
            Library.Log("F6: building the two voids (the expensive "
                        + "step, paid once)");
            oCore.BuildVoids();

            Library.Log("F6: sealing, healthy solid");
            Voxels voxHealthy = oCore.voxSolid(
                bWithPrintFeatures: true);
            WriteSeal(oCore, voxHealthy, strOutDir, "f6_seal.json",
                      "none");

            Library.Log("F6: sealing, sabotage = hole");
            Voxels voxHole = oCore.voxSolid(
                bWithPrintFeatures: true, strSabotage: "hole");
            WriteSeal(oCore, voxHole, strOutDir, "f6_seal_hole.json",
                      "hole");

            Library.Log("F6: sealing, sabotage = clip");
            Voxels voxClip = oCore.voxSolid(
                bWithPrintFeatures: true, strSabotage: "clip");
            WriteSeal(oCore, voxClip, strOutDir, "f6_seal_clip.json",
                      "clip");

            Library.Log("F6: parity");
            ParityReport.WriteParityJson(
                oCore, Path.Combine(strOutDir, "f6_parity.json"));

            Library.Log("F6: interference");
            ParityReport.WriteInterferenceJson(
                oCore, Path.Combine(strOutDir,
                                    "f6_interference.json"));

            Library.Log("F6: dry print");
            Voxels voxAssembly = null;
            foreach ((string strName, Func<Voxels> fn)
                     in HXBuilder.PartBuilders(oCore))
            {
                Voxels vox = fn();
                string strPart = Path.Combine(
                    strOutDir, $"{p.OutputName}_{strName}.stl");
                vox.mshAsMesh().SaveToStlFile(strPart);
                vox.CalculateProperties(out float fVol, out _);
                Library.Log(
                    $"  {strName}: {fVol:F0} mm^3 -> {strPart}");
                voxAssembly = voxAssembly == null
                    ? vox : voxAssembly + vox;
            }
            voxAssembly.mshAsMesh().SaveToStlFile(
                Path.Combine(strOutDir, p.OutputName + ".stl"));
        }

        static void WriteSeal(HXCore oCore, Voxels voxSolid,
                              string strOutDir, string strName,
                              string strSabotage)
        {
            SealingResult r = Sealing.Run(oCore, voxSolid);
            ParityReport.WriteSealingResult(
                r, Path.Combine(strOutDir, strName), strSabotage);
        }
    }
}
