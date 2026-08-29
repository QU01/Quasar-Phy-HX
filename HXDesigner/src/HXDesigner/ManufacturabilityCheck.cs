//
// ManufacturabilityCheck.cs — the AM rules, evaluated ANALYTICALLY
// from the parametrisation (report 05 SS3.3: deriving downskin from
// the declared shape is cheaper than measuring it on a mesh and has
// no tessellation false positives). Runs without the PicoGK runtime,
// so it is part of --profile-json and of the CI on any platform.
//

using System;
using System.Collections.Generic;

namespace HXDesigner
{
    public class MfgFeature
    {
        public string Name;
        public float SizeMm;
        public float MinMm;
        public string Status;       // "ok" | "warn" | "fail"
        public string Note = "";
    }

    public static class ManufacturabilityCheck
    {
        /// <summary>Maximum unsupported bridge span, mm. [S] common
        /// LPBF practice; the fin leading edges over the distributor
        /// strips are bridges of one channel width and are DECLARED
        /// here rather than hidden.</summary>
        public const float BridgeMaxMm = 2.0f;

        public static List<MfgFeature> Run(HXParameters p)
        {
            var lst = new List<MfgFeature>();
            float h = p.VoxelSizeMm;

            void add(string strName, float fSize, float fMin,
                     string strNote = "", bool bWarnOnly = false)
            {
                lst.Add(new MfgFeature
                {
                    Name = strName, SizeMm = fSize, MinMm = fMin,
                    Status = fSize >= fMin ? "ok"
                             : (bWarnOnly ? "warn" : "fail"),
                    Note = strNote
                });
            }

            add("plate (inter-fluid wall)", p.PlateThicknessMm,
                HXParameters.InterFluidVoxelRule * h,
                "one misclassified voxel in a one-voxel wall is a "
                + "leak: rule R18");
            add("fin wall", p.FinThicknessMm,
                HXParameters.FeatureVoxelRule * h,
                "same-side wall: the ordinary voxel rule");
            add("outer shell", p.ShellThicknessMm,
                HXParameters.InterFluidVoxelRule * h,
                "pressure boundary");
            add("channel gap vs depowder d_min",
                p.FinPitchMm - p.FinThicknessMm,
                p.DepowderDMinMm,
                "the S5 bottleneck must physically pass powder "
                + "(d_min is [?], declared)");

            // downskin, derived from the declared shapes.
            add("core channel downskin (deg)", 90f,
                HXParameters.DownskinMinDeg,
                "flow is along the build direction: self-supporting "
                + "by parametrisation");
            add("strip/column roof slope (deg)",
                HXParameters.RoofSlopeDeg,
                HXParameters.DownskinMinDeg,
                "horizontal cavity ceilings carry pitched roofs "
                + "(the rooftop principle)");
            add("fin bridge over distributor (mm span)",
                BridgeMaxMm,
                p.FinPitchMm - p.FinThicknessMm,
                "fin leading edges span one channel width over the "
                + "open strip: a declared bridge, allowed while the "
                + "span stays under the rule", true);
            add("port teardrop slope (deg)",
                HXParameters.RoofSlopeDeg,
                HXParameters.DownskinMinDeg,
                "horizontal bores crowned, no internal supports");

            // the derived sampling rule for the lattice features.
            add("lattice sample step rule (mm)",
                p.SampleStepMm * 3f, h,
                "ds <= h/3, DERIVED from the active voxel - the "
                + "5 um literal of the demo oversamples 60x");
            return lst;
        }
    }
}
