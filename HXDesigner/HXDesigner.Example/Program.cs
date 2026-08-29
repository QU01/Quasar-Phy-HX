//
// Program.cs — Phy-HX bridge: phyhx_contract.json -> STLs, or the
// F6 reports. Byte-compatible with the subprocess calls of
// validation/run_f6_gate.py.
//
//   Example.dll <phyhx_contract.json> [outDir] [voxelMm]
//       [--patch P,C,S]            patch size: periods,cells,strips
//       --profile-json             pure mathematics, NO PicoGK runtime
//       --sealing-json <f>         S1..S5 on the final solid
//         [--sabotage hole|clip]   deliberate defect (negative test)
//       --parity-json <f>          area/volume parity, the F4 debt
//       --interference-json <f>    print features vs fluid
//       (default)                  build STLs + dry assembly
//

using System;
using System.Globalization;
using System.IO;
using HXDesigner;

namespace HXDesigner.Example
{
    internal static class Program
    {
        public static int Main(string[] args)
        {
            if (args.Length == 0)
            {
                Console.Error.WriteLine(
                    "Usage: Example.dll <phyhx_contract.json> [outDir]"
                    + " [voxelMm] [--patch P,C,S]");
                Console.Error.WriteLine(
                    "       --profile-json | --sealing-json <f> "
                    + "[--sabotage hole|clip] | --parity-json <f> | "
                    + "--interference-json <f>");
                return 1;
            }
            string strJson = Path.GetFullPath(args[0]);
            if (!File.Exists(strJson))
            {
                Console.Error.WriteLine($"missing: {strJson}");
                return 1;
            }
            HXParameters p = PhyHXImport.FromContractJson(strJson);
            if (args.Length > 2 && float.TryParse(args[2],
                    NumberStyles.Float, CultureInfo.InvariantCulture,
                    out float fVoxel))
                p.VoxelSizeMm = fVoxel;

            int iPatch = Array.IndexOf(args, "--patch");
            if (iPatch >= 0 && iPatch + 1 < args.Length)
            {
                string[] a = args[iPatch + 1].Split(',');
                p.PatchPeriods = int.Parse(a[0]);
                p.PatchCells = int.Parse(a[1]);
                p.PatchStrips = int.Parse(a[2]);
            }

            if (Array.IndexOf(args, "--profile-json") >= 0)
            {
                Console.Out.Write(ParityReport.strProfileJson(p));
                return 0;
            }

            string strOutDir = args.Length > 1
                               && !args[1].StartsWith("--")
                ? Path.GetFullPath(args[1])
                : Path.Combine(Environment.CurrentDirectory, "output");

            Console.WriteLine($"[PhyHX] {strJson}");
            Console.WriteLine(
                $"        patch {p.PatchPeriods}x{p.PatchCells}x"
                + $"{p.PatchStrips}, voxel {p.VoxelSizeMm} mm, route "
                + p.Route);

            string strArgValue(string strFlag)
            {
                int i = Array.IndexOf(args, strFlag);
                return i >= 0 && i + 1 < args.Length
                    ? args[i + 1] : null;
            }

            int iFin = Array.IndexOf(args, "--fin");
            if (iFin >= 0 && iFin + 1 < args.Length)
                p.FoldedFin = args[iFin + 1] != "idealized";

            int iDm = Array.IndexOf(args, "--depowder-dmin");
            if (iDm >= 0 && iDm + 1 < args.Length)
                p.DepowderDMinMm = float.Parse(
                    args[iDm + 1], CultureInfo.InvariantCulture);

            if (Array.IndexOf(args, "--reader-debug") >= 0)
            {
                PicoGK.Library.Go(p.VoxelSizeMm,
                    () => Sealing.ReaderDebug(),
                    System.IO.Path.Combine(strOutDir, "PicoGK.log"),
                    true, "reader debug");
                return 0;
            }

            if (Array.IndexOf(args, "--f6-all") >= 0)
            {
                F6All.Run(p, strOutDir);
                Console.WriteLine($"        -> {strOutDir}");
                return 0;
            }

            string strSeal = strArgValue("--sealing-json");
            if (strSeal != null)
            {
                HXBuilder.BuildSealingReport(
                    p, strOutDir, Path.GetFullPath(strSeal),
                    strArgValue("--sabotage"));
                Console.WriteLine($"        -> {strSeal}");
                return 0;
            }
            string strPar = strArgValue("--parity-json");
            if (strPar != null)
            {
                HXBuilder.BuildParityReport(
                    p, strOutDir, Path.GetFullPath(strPar));
                Console.WriteLine($"        -> {strPar}");
                return 0;
            }
            string strInt = strArgValue("--interference-json");
            if (strInt != null)
            {
                HXBuilder.BuildInterferenceReport(
                    p, strOutDir, Path.GetFullPath(strInt));
                Console.WriteLine($"        -> {strInt}");
                return 0;
            }

            string strStl = HXBuilder.Build(p, strOutDir);
            Console.WriteLine($"        -> {strStl}");
            return 0;
        }
    }
}
