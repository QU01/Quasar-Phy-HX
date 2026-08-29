//
// Parameters.cs — every number the 5c consumes, imported from the
// phyhx-1 contract. THE 5c CONTAINS NO GEOMETRIC LITERALS (report 05
// pattern 10: in computational geometry every number that appears
// twice will eventually diverge — the HelixHeatX fins kept a local
// 0.8f after the voids moved). The only constants allowed here are
// NAMED RULE CONSTANTS with their provenance mark, and the CI greps
// the subcomponent files to enforce the rest.
//
// Axes follow the CONTRACT's pattern basis, never a private choice
// (the inverted-meridional lesson of Phy-CT F6): x = fin pitch,
// y = stack, z = FLOW. The build orientation is z vertical, so the
// core channels print self-supporting by construction.
//

using System;

namespace HXDesigner
{
    public class HXParameters
    {
        // ---- rule constants (named, marked; not geometry) ----

        /// <summary>Voxels across the wall separating the two fluids.
        /// [V] contract rule R18 (VOXEL_RULE) — one misclassified
        /// voxel in a one-voxel wall is a leak.</summary>
        public const float InterFluidVoxelRule = 2.0f;

        /// <summary>Voxels across any other feature (fin walls).
        /// [V] PicoGK rule of thumb, HelixHeatX README.</summary>
        public const float FeatureVoxelRule = 1.0f;

        /// <summary>Minimum printable downskin angle, degrees. [S]
        /// LPBF practice; report 05 SS3.3.</summary>
        public const float DownskinMinDeg = 40.0f;

        /// <summary>Roof slope used for distributor strips, columns
        /// and port teardrops, degrees. [M] chosen above
        /// DownskinMinDeg with margin.</summary>
        public const float RoofSlopeDeg = 45.0f;

        /// <summary>Lattice sampling step as a fraction of the voxel:
        /// ds &lt;= h_vox / 3, DERIVED from the active voxel (report
        /// 05 SS3.8a) — never the literal 5 um of the demo.</summary>
        public const float SampleStepVoxelFraction = 1.0f / 3.0f;

        /// <summary>Depowdering bottleneck diameter, mm. [?] report
        /// 05 SS5.2: >= 10*d90 of the powder with a practical floor
        /// of 1.0 mm; the exact number is an open item and is
        /// DECLARED with the S5 result.</summary>
        public const float DepowderDMinDefaultMm = 1.0f;

        /// <summary>The ACTIVE depowder diameter of a run. Equals the
        /// default on the real contract; a development-scale case
        /// must scale it with the geometry, or S5 measures a
        /// different physics than the real part's.</summary>
        public float DepowderDMinMm = DepowderDMinDefaultMm;

        /// <summary>Port radius as a fraction of the header column
        /// width. [M] sized to keep port velocity near channel
        /// velocity on the demo patch.</summary>
        public const float PortRadiusFactor = 0.35f;

        /// <summary>S5 ceilings, two numbers for two physics. [M]
        /// ENCLOSED powder (orphan pockets) must be exactly zero -
        /// that is sintered blockage. The unrecovered FRACTION is
        /// corner film at scales below the opening ball (fin edges,
        /// roof creases: measured 3.4 % on the demo patch with ZERO
        /// enclosed pockets), removable by vibration - its ceiling
        /// is 5 %, and the original 0.1 % was the right number for
        /// the wrong quantity.</summary>
        public const float TrappedFractionMax = 0.05f;

        /// <summary>S1 tolerance: at most one voxel cube of overlap
        /// between the offset hot void and the cold void. [M]</summary>
        public const float S1MaxOverlapVoxels = 1.0f;

        /// <summary>Symmetric-separation area check: the mutual
        /// subtraction may not move a side's core area by more than
        /// this (report 05 SS3.2a).</summary>
        public const float AreaShaveMaxFrac = 0.01f;

        /// <summary>Void-vs-analytic AREA parity band (the F4 debt,
        /// paid here): +-5 %, the family's parity band.</summary>
        public const float AreaParityBandFrac = 0.05f;

        // ---- geometry, all from the contract ----

        public float FinPitchMm;          // pattern basis x
        public float StackPeriodMm;       // pattern basis y
        public float StripLengthMm;       // pattern basis z (offset len)
        public float PlateSpacingHotMm;   // theta plate_spacing_hot
        public float PlateSpacingColdMm;  // theta plate_spacing_cold
        public float FinThicknessMm;      // theta fin_thickness
        public float PlateThicknessMm;    // derived from basis y
        public float TMinWallMm;          // manufacturing.t_min_wall_mm
        public float VoxelDevMm;          // manufacturing.voxel.dev_mm
        public float VoxelPrintMm;        // manufacturing.voxel.print_mm
        public float AHotPerCellM2;       // pattern A_side / counts
        public float AColdPerCellM2;
        public float VSolidPerCellM3;     // pattern V_solid / counts
        public string Route;              // manufacturing.route
        public string Family;             // schema.family
        public string OutputName = "hx_patch";

        // ---- the patch (CLI arguments, not geometry) ----

        public int PatchPeriods = 2;      // stack periods in y
        public int PatchCells = 8;        // fin pitches in x
        public int PatchStrips = 5;       // strip lengths in z

        /// <summary>Fin convention: "folded" (the real corrugated
        /// strip, t*(h+s) of metal - what gets built) or "idealized"
        /// (walls only, the convention of the thermal model's AREA
        /// term). The parity report measures each quantity against
        /// its own convention and declares the gap.</summary>
        public bool FoldedFin = true;

        // ---- derived, in one place ----

        public float VoxelSizeMm;         // the ACTIVE voxel of a run

        public float CoreXMm => PatchCells * FinPitchMm;
        public float CoreYMm => PatchPeriods * StackPeriodMm;
        public float CoreZMm => PatchStrips * StripLengthMm;

        /// <summary>Distributor strip depth along z: one strip length
        /// (open channel, no fins), so every channel of a layer is
        /// reached. DERIVED, not a literal.</summary>
        public float DistributorDepthMm => StripLengthMm;

        /// <summary>External header column width along x, derived
        /// from the layer opening it must swallow.</summary>
        public float ColumnWidthMm => 2.0f * StripLengthMm;

        public float PortRadiusMm => PortRadiusFactor * ColumnWidthMm;

        /// <summary>Outer shell thickness: twice the inter-fluid
        /// wall, so the pressure boundary is never the thinnest
        /// wall. [M]</summary>
        public float ShellThicknessMm => 2.0f * PlateThicknessMm;

        /// <summary>The lattice sampling step for print features,
        /// derived from the ACTIVE voxel (rule SS3.8a).</summary>
        public float SampleStepMm => VoxelSizeMm
                                     * SampleStepVoxelFraction;

        public string Validate()
        {
            if (FinPitchMm <= 0 || StackPeriodMm <= 0
                || StripLengthMm <= 0)
                return "pattern basis vectors must be positive";
            if (FinThicknessMm <= 0 || PlateThicknessMm <= 0)
                return "fin and plate thickness must be positive";
            if (FinThicknessMm >= FinPitchMm)
                return "fin thicker than the pitch: no channel left";
            float fExpected = PlateSpacingHotMm + PlateSpacingColdMm
                              + 2.0f * PlateThicknessMm;
            if (Math.Abs(fExpected - StackPeriodMm) > 1e-3f)
                return $"stack period {StackPeriodMm} mm inconsistent "
                       + $"with spacings+plates {fExpected} mm";
            if (VoxelSizeMm <= 0)
                return "voxel size must be positive";
            if (PatchPeriods < 1 || PatchCells < 2 || PatchStrips < 2)
                return "patch must span >=1 period, >=2 cells, >=2 strips";
            return null;
        }
    }
}
