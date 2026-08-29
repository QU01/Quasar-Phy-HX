// contract-block: core
//
// WallShell.cs — the SOLID, derived, never drawn. Two steps:
//
// 1) SYMMETRIC mutual separation (report 05 SS3.2a): each side is
//    subtracted against the ORIGINAL copy of the other, dilated by
//    the wall thickness. The HelixHeatX sequence is asymmetric - the
//    second line uses the already-eroded first void, so the cold
//    side loses less volume than the hot - and for an engineering
//    model that means A_hot and A_cold stop being what the L0 used.
//    Here the design already separates the sides by parametrisation,
//    so the subtraction is INSURANCE, and the area it shaves is
//    MEASURED (ParityReport.cs): |A/A_target - 1| <= 1 %.
//
// 2) The shell: (hot + cold) offset outwards minus the voids. No
//    trailing `&= boundingBox` — the derived solid is already finite,
//    and a final box clip is exactly the silent-leak pattern report
//    05 SS3.2b warns about (it can open a channel to the outside
//    with no error). The sabotage mode exists so the S-checks can be
//    shown to CATCH that pattern, not merely to pass.
//

using System;
using System.Numerics;
using PicoGK;

namespace HXDesigner
{
    public partial class HXCore
    {
        public Voxels m_voxHotVoid;      // after separation
        public Voxels m_voxColdVoid;
        public Voxels m_voxHotRaw;       // before separation
        public Voxels m_voxColdRaw;

        /// <summary>Build both voids and apply the symmetric mutual
        /// subtraction against ORIGINALS.</summary>
        public void BuildVoids()
        {
            m_voxHotRaw = voxSideVoidRaw(true);
            m_voxColdRaw = voxSideVoidRaw(false);
            float w = m_p.PlateThicknessMm;
            m_voxHotVoid = m_voxHotRaw.voxDuplicate();
            m_voxHotVoid.BoolSubtract(m_voxColdRaw.voxOffset(w));
            m_voxColdVoid = m_voxColdRaw.voxDuplicate();
            m_voxColdVoid.BoolSubtract(m_voxHotRaw.voxOffset(w));
        }

        /// <summary>The derived solid: shell around both voids,
        /// minus the voids, base-projected for the build plate.</summary>
        public Voxels voxSolid(bool bWithPrintFeatures = true,
                               string strSabotage = null)
        {
            if (m_voxHotVoid == null)
                BuildVoids();
            Voxels voxFluid = m_voxHotVoid + m_voxColdVoid;
            Voxels voxOuter = voxFluid.voxOffset(m_p.ShellThicknessMm);
            Voxels voxSolid = voxOuter - voxFluid;

            if (bWithPrintFeatures)
            {
                voxSolid.BoolAdd(voxIoSupports());
                voxSolid.BoolSubtract(voxPrintWeb(voxSolid));
            }

            // Open the port mouths. LAST boolean before any
            // sabotage: one more operation that could pierce a wall,
            // which is exactly why S1-S5 run after everything.
            voxSolid.BoolSubtract(voxIoCuts());

            // Deliberate defects, ONLY for proving the S-checks bite:
            //   "hole"  drills through the plate between the sides;
            //   "clip"  the report-05 SS3.2b pattern: a final box AND
            //           that opens the hot channel to the outside.
            if (strSabotage == "hole")
            {
                (float yLo, float yHi) = LayerY(true, 0);
                var vecHole = new Vector3(0.5f * m_p.CoreXMm, yHi
                                          + 0.5f * m_p.PlateThicknessMm,
                                          0.5f * m_p.CoreZMm);
                voxSolid.BoolSubtract(Voxels.voxSphere(
                    vecHole, 2.0f * m_p.PlateThicknessMm));
            }
            else if (strSabotage == "clip")
            {
                // Clip INSIDE the hot port tube: the wall of the
                // outer half of the tube vanishes and the bore is
                // open to the air - geometrically impeccable and
                // silent, exactly the SS3.2b pattern. (The first
                // version clipped at the analysis margin, in thin
                // air, and sabotaged nothing.)
                var oBox = oSideBounds();
                (float hotX, _) = PortMouthX();
                var oClip = new BBox3(
                    new Vector3(hotX + 0.5f * PortLengthMm,
                                oBox.vecMin.Y, oBox.vecMin.Z),
                    oBox.vecMax);
                voxSolid.Trim(oClip);
            }
            return voxSolid;
        }
    }
}
