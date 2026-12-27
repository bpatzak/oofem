/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */


#ifndef solid2dloop_h
#define solid2dloop_h

#include "sm/Elements/elementtraits.h"
#include "sm/Elements/structural2delement.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "sm/CrossSections/simplecrosssection.h"
#include "sm/Materials/structuralms.h"
#include "sm/Materials/structuralmaterial.h"
#include "floatarray.h"
#include "floatarrayf.h"
#include "floatmatrix.h"
#include "floatmatrixf.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "node.h"
#include "error.h"

#include <type_traits>

namespace oofem {
/**
 * The loops of a plane stress (NS = 3), plane strain (NS = 4) or axisymmetric (NS = 6) element over its integration
 * points (internal forces and stiffness, the NLStructuralElement loops with nlGeometry == 0, and with nlGeometry == 1 in
 * the total Lagrangian formulation: the *F functions with the kinematics Solid2dFinite), with fixed
 * size arrays and the geometry G (IsoGeometry2d, Tri3Geometry; AxiGeometry2d for NS = 6; in
 * src/core/batch/elementgeometry.h) and kinematics Solid2d<G::NN, NS> (Axisym2d<G::NN> for NS = 6) of
 * src/sm/Elements/elementtraits.h,
 * evaluated with double: the 2D counterpart of Solid3dLoop (see there), the same functions as the batched path
 * evaluates with Lanes. They differ from the generic loops (dense B products) only by rounding; the geometry (dN/dx,
 * dV with the thickness) is exactly that of the generic loops (checked in Debug builds).
 *
 * With ReducedShear (the reduced integration of the shear term of PlaneStress2d; of the hoop and shear terms of
 * L4Axisymm, Q4Axisymm), the shear row (and the hoop row) of B takes dN/dx (and N / r) at one point of the element
 * (sc, its center) instead of the integration point, as the element's computeBmatrixAt.
 *
 * The material is called through the cross section with fixed size arrays (giveRealStress_PlaneStress or
 * giveRealStress_PlaneStrain, giveRealStress_3d in axisymmetry, and the stiffness; at large deformations
 * giveFirstPKStress_* and giveStiffnessMatrix_dPdF_* of the same modes, and the Debug builds check the rows of BH
 * against the element's computeBHmatrixAt); with a material orientation (StructuralElement::hasMaterialOrientation)
 * through the element (computeStressVector, computeConstitutiveMatrixAt), which rotates them.
 */
template< class G, int NS, bool ReducedShear = false >
struct Solid2dLoop {
    static_assert(( NS == 6 ) == ( G :: ND == 3 ), "the axisymmetric kinematics need the axisymmetric geometry");
    static constexpr int NN = G :: NN, ND = G :: ND, NDOF = 2 * NN, NGEO = G :: NGEO;
    /// Largest number of integration points of the stiffness (its arrays are on the stack).
    static constexpr int NIPMAX = 64;
    typedef std :: conditional_t< NS == 6, Axisym2d< NN >, Solid2d< NN, NS > >K;
    typedef typename G :: DNdxi DNdxi;

    /// Node coordinates of the element (x, y of node 1, node 2, ...; the x-y plane of the interpolation).
    static void nodeCoordinates(Element &e, double *x)
    {
        for ( int a = 0; a < NN; a++ ) {
            const auto &c = e.giveNode(a + 1)->giveCoordinates();
            x [ 2 * a ] = c [ 0 ];
            x [ 2 * a + 1 ] = c [ 1 ];
        }
    }

    /// Thickness at gp, as Structural2DElement::computeVolumeAround takes it (none in axisymmetry: 1, not used).
    static double thickness(Element &e, GaussPoint *gp)
    {
        if constexpr ( NS == 6 ) {
            ( void ) e;
            ( void ) gp;
            return 1.;
        } else {
            return e.giveCrossSection()->give(CS_Thickness, gp);
        }
    }

    /// dN/dx (and N / r) of the shear (and hoop) row of B: sc with ReducedShear, else those of the integration point d.
    static const double ( *shearRow(const double ( *sc ) [ ND ] [ NN ], const double d [ ND ] [ NN ]) ) [ NN ]
    {
        if constexpr ( ReducedShear ) {
            return * sc;
        } else {
            ( void ) sc;
            return d;
        }
    }

    /**
     * Debug check of dN/dx and dV against the generic B matrix and volume (exact equality: the same steps are
     * evaluated). Stops with an error if they differ.
     */
    static void check(const Element &e, const FloatMatrix &B, double dVgeneric, const double d [ ND ] [ NN ],
                      const double s [ ND ] [ NN ], double dV)
    {
        constexpr int XY = K :: XY + 1;
        bool same = B.giveNumberOfRows() == NS && B.giveNumberOfColumns() == NDOF && dVgeneric == dV;
        for ( int a = 0; same && a < NN; a++ ) {
            const int u = 2 * a + 1, v = 2 * a + 2;
            same = B.at(1, u) == d [ 0 ] [ a ] && B.at(2, v) == d [ 1 ] [ a ] && B.at(XY, u) == s [ 1 ] [ a ] &&
                   B.at(XY, v) == s [ 0 ] [ a ];
            if constexpr ( NS == 6 ) {
                same = same && B.at(K :: HOOP + 1, u) == s [ 2 ] [ a ];
            }
        }
        if ( !same ) {
            OOFEM_ERROR("fixed size dN/dx or volume differs from the generic B matrix (element %d)", e.giveNumber() );
        }
    }

    /**
     * Whether the material stiffness at gp is symmetric (then the element stiffness is assembled from its upper
     * blocks), as Solid3dLoop::isSymmetric.
     */
    static bool isSymmetric(StructuralCrossSection *cs, GaussPoint *gp, MatResponseMode rMode)
    {
        if ( dynamic_cast< SimpleCrossSection * >( cs ) ) {
            return cs->giveMaterial(gp)->isCharacteristicMtrxSymmetric(rMode);
        }
        return cs->isCharacteristicMtrxSymmetric(rMode);
    }

    /**
     * Stresses sig at gp from the strains eps (NS values each): through the cross section, or with a material
     * orientation through the element (computeStressVector, which rotates them).
     */
    static void stress(Structural2DElement &e, StructuralCrossSection *cs, const double *eps, GaussPoint *gp,
                       TimeStep *tStep, bool matRotation, double *sig)
    {
        if ( !matRotation ) {
            if constexpr ( NS == 3 ) {
                auto s = cs->giveRealStress_PlaneStress(FloatArrayF< 3 > { eps [ 0 ], eps [ 1 ], eps [ 2 ] }, gp, tStep);
                for ( int k = 0; k < 3; k++ ) {
                    sig [ k ] = s [ k ];
                }
            } else if constexpr ( NS == 4 ) {
                auto s = cs->giveRealStress_PlaneStrain(FloatArrayF< 4 > { eps [ 0 ], eps [ 1 ], eps [ 2 ], eps [ 3 ] }, gp, tStep);
                for ( int k = 0; k < 4; k++ ) {
                    sig [ k ] = s [ k ];
                }
            } else {
                auto s = cs->giveRealStress_3d(FloatArrayF< 6 > { eps [ 0 ], eps [ 1 ], eps [ 2 ], eps [ 3 ], eps [ 4 ], eps [ 5 ] },
                                               gp, tStep);
                for ( int k = 0; k < 6; k++ ) {
                    sig [ k ] = s [ k ];
                }
            }
        } else {
            // local (rare case): the material may evaluate other elements with this loop on the same thread (FE2)
            FloatArray ea(NS), sa;
            for ( int k = 0; k < NS; k++ ) {
                ea [ k ] = eps [ k ];
            }
            e.computeStressVector(sa, ea, gp, tStep);
            for ( int k = 0; k < NS; k++ ) {
                sig [ k ] = sa [ k ];
            }
        }
    }

    /// Material stiffness at gp (NS x NS, row major into Dp), through the cross section or the element (see stress).
    static void materialStiffness(Structural2DElement &e, StructuralCrossSection *cs, MatResponseMode rMode,
                                  GaussPoint *gp, TimeStep *tStep, bool matRotation, double *Dp)
    {
        if ( !matRotation ) {
            if constexpr ( NS == 3 ) {
                auto Dm = cs->giveStiffnessMatrix_PlaneStress(rMode, gp, tStep);
                for ( int i = 0; i < 3; i++ ) {
                    for ( int j = 0; j < 3; j++ ) {
                        Dp [ 3 * i + j ] = Dm(i, j);
                    }
                }
            } else if constexpr ( NS == 4 ) {
                auto Dm = cs->giveStiffnessMatrix_PlaneStrain(rMode, gp, tStep);
                for ( int i = 0; i < 4; i++ ) {
                    for ( int j = 0; j < 4; j++ ) {
                        Dp [ 4 * i + j ] = Dm(i, j);
                    }
                }
            } else {
                auto Dm = cs->giveStiffnessMatrix_3d(rMode, gp, tStep);
                for ( int i = 0; i < 6; i++ ) {
                    for ( int j = 0; j < 6; j++ ) {
                        Dp [ 6 * i + j ] = Dm(i, j);
                    }
                }
            }
        } else {
            FloatMatrix Dg; // local: see stress
            e.computeConstitutiveMatrixAt(Dg, rMode, gp, tStep);
            for ( int i = 0; i < NS; i++ ) {
                for ( int j = 0; j < NS; j++ ) {
                    Dp [ NS * i + j ] = Dg(i, j);
                }
            }
        }
    }

    /**
     * Internal forces f = sum B^T sigma dV.
     * @param e Element.
     * @param answer Internal forces (NDOF).
     * @param u Element unknowns (NDOF; initial displacements already subtracted). Owned by the caller and not
     * shared: a material may evaluate other elements with this loop on the same thread (FE2: the RVE).
     * @param x Node coordinates (see nodeCoordinates).
     * @param tStep Time step.
     * @param useUpdatedGpRecord If 1, the stresses of the material statuses are used.
     * @param matRotation Material orientation of the element (the material is called through the element).
     * @param sc dN/dx for the shear row of B (in axisymmetry also N / r for the hoop row) with ReducedShear (at the
     * element center); not used otherwise.
     * @param dNdxiAt Callable (GaussPoint *gp, DNdxi &n) giving dN/dxi at gp.
     * @param checkAt Callable (GaussPoint *gp, FloatMatrix &B, double &dV) giving the generic B and volume, called
     * only in Debug builds (see check).
     */
    template< class DNdxiAt, class CheckAt >
    static void internalForces(Structural2DElement &e, FloatArray &answer, const double *u, const double *x,
                               TimeStep *tStep, int useUpdatedGpRecord, bool matRotation, const double ( *sc ) [ ND ] [ NN ],
                               DNdxiAt dNdxiAt, CheckAt checkAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        double f [ NDOF ];
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ ND ] [ NN ];
            G :: geometry(n, gp->giveWeight(), thickness(e, gp), x, g);
            G :: dNdx(n, g, d);
            const double ( *s ) [ NN ] = shearRow(sc, d);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, d, s, G :: dV(g) );
#else
            ( void ) checkAt;
#endif
            double sig [ NS ];
            if ( useUpdatedGpRecord == 1 ) {
                auto status = static_cast< StructuralMaterialStatus * >( cs->giveMaterial(gp)->giveStatus(gp) );
                // with a material orientation the status keeps the stress in the material axes: rotated by the element
                FloatArray rotated;
                if ( matRotation ) {
                    e.giveStatusStressVector(rotated, gp);
                }
                const FloatArray &st = matRotation ? rotated : status->giveStressVector();
                if ( st.giveSize() == 0 ) {
                    break; // as the generic loop (no stress yet)
                }
                // a material evaluated by its 3D implementation keeps the full stress: reduced to the components of
                // the material mode as in the generic loop
                static thread_local FloatArray reduced; // only until the copy (no material call in between)
                const FloatArray *s = & st;
                if ( NS != 6 && st.giveSize() == 6 ) {
                    StructuralMaterial :: giveReducedSymVectorForm(reduced, st, gp->giveMaterialMode() );
                    s = & reduced;
                }
                if ( s->giveSize() != NS ) {
                    OOFEM_ERROR("stress of the material status has %d components, %d expected (element %d)",
                                s->giveSize(), NS, e.giveNumber() );
                }
                for ( int k = 0; k < NS; k++ ) {
                    sig [ k ] = ( * s ) [ k ];
                }
            } else {
                double eps [ NS ];
                K :: strain(d, s, u, eps);
                stress(e, cs, eps, gp, tStep, matRotation, sig);
            }
            K :: addForces(d, s, sig, G :: dV(g), f);
        }
        answer.resize(NDOF);
        for ( int k = 0; k < NDOF; k++ ) {
            answer [ k ] = f [ k ];
        }
    }

    /**
     * The strains and stresses at the integration points for the unknowns u, which the material statuses keep (as
     * Solid3dLoop::updateInternalState).
     * @param active Whether the element is active (an inactive one has zero strains).
     * @see internalForces for the other parameters.
     */
    template< class DNdxiAt >
    static void updateInternalState(Structural2DElement &e, const double *u, const double *x, TimeStep *tStep,
                                    bool active, bool matRotation, const double ( *sc ) [ ND ] [ NN ], DNdxiAt dNdxiAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ ND ] [ NN ], eps [ NS ], sig [ NS ];
            G :: geometry(n, gp->giveWeight(), thickness(e, gp), x, g);
            G :: dNdx(n, g, d);
            if ( active ) {
                K :: strain(d, shearRow(sc, d), u, eps);
            } else {
                for ( int k = 0; k < NS; k++ ) {
                    eps [ k ] = 0.;
                }
            }
            stress(e, cs, eps, gp, tStep, matRotation, sig);
        }
    }

    /**
     * Stiffness K = sum B^T D B dV (blocks summed over the integration points, see Solid2d::stiffness).
     * @return False if the default integration rule has more than NIPMAX points (then the caller uses the generic
     * loop).
     * @see internalForces for the parameters.
     */
    template< class DNdxiAt, class CheckAt >
    static bool stiffness(Structural2DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep,
                          const double *x, bool matRotation, const double ( *sc ) [ ND ] [ NN ], DNdxiAt dNdxiAt,
                          CheckAt checkAt)
    {
        IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
        const int nip = ir->giveNumberOfIntegrationPoints();
        if ( nip > NIPMAX ) {
            return false;
        }
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        const bool symmetric = isSymmetric(cs, ir->getIntegrationPoint(0), rMode);
        double dN [ NIPMAX ] [ ND ] [ NN ], dV [ NIPMAX ], D [ NIPMAX * NS * NS ];
        for ( int ip = 0; ip < nip; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ];
            G :: geometry(n, gp->giveWeight(), thickness(e, gp), x, g);
            G :: dNdx(n, g, dN [ ip ]);
            dV [ ip ] = G :: dV(g);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, dN [ ip ], shearRow(sc, dN [ ip ]), dV [ ip ]);
#else
            ( void ) checkAt;
#endif
            materialStiffness(e, cs, rMode, gp, tStep, matRotation, D + NS * NS * ip);
        }
        double Kb [ NDOF * NDOF ];
        if constexpr ( ReducedShear ) {
            K :: template stiffness< NIPMAX, true >(nip, dN, sc, dV, D, symmetric, Kb);
        } else {
            K :: template stiffness< NIPMAX >(nip, dN, dV, D, symmetric, Kb);
        }
        answer.resize(NDOF, NDOF);
        for ( int i = 0; i < NDOF; i++ ) {
            for ( int j = 0; j < NDOF; j++ ) {
                answer(i, j) = Kb [ i * NDOF + j ];
            }
        }
        return true;
    }

    // --- large deformations (nlGeometry 1, total Lagrangian; a material orientation is refused at input) ---

    typedef Solid2dFinite< NN, NS >KF;
    static constexpr int NF = KF :: NF;
    /**
     * Whether the rows du/dy, dv/dx of BH take the values at the element center (sc): only in plane stress
     * (PlaneStress2d builds its BH with the reduced shear like its B); the reduced integration of plane strain
     * (Quad1PlaneStrain_reducedShearIntegration) and axisymmetric elements (L4Axisymm, Q4Axisymm) is in B only, their
     * BH takes all rows at the integration point (PlaneStrainElement, AxisymElement::computeBHmatrixAt).
     */
    static constexpr bool ReducedBH = ReducedShear && NS == 3;

    /// The values s of the rows du/dy, dv/dx (and the hoop row) of BH: sc with ReducedBH, else d.
    static const double ( *rowsBH(const double ( *sc ) [ ND ] [ NN ], const double d [ ND ] [ NN ]) ) [ NN ]
    {
        if constexpr ( ReducedBH ) {
            return * sc;
        } else {
            ( void ) sc;
            return d;
        }
    }

    /**
     * Debug check of the rows of BH used by the *F functions (d, and s = rowsBH) against the element's
     * computeBHmatrixAt (exact equality: the same steps are evaluated; all other entries zero). Stops with an error if
     * they differ (an element whose BH is built otherwise than ReducedBH assumes).
     */
    static void checkBH(const Element &e, const FloatMatrix &BH, const double d [ ND ] [ NN ], const double s [ ND ] [ NN ])
    {
        bool same = BH.giveNumberOfRows() == NF && BH.giveNumberOfColumns() == NDOF;
        for ( int a = 0; same && a < NN; a++ ) {
            for ( int r = 0; same && r < NF; r++ ) {
                double eu = 0., ev = 0.;
                if ( r == KF :: UX ) {
                    eu = d [ 0 ] [ a ];
                } else if ( r == KF :: UY ) {
                    eu = s [ 1 ] [ a ];
                } else if ( r == KF :: HOOP ) {
                    eu = s [ ND - 1 ] [ a ];
                }
                if ( r == KF :: VY ) {
                    ev = d [ 1 ] [ a ];
                } else if ( r == KF :: VX ) {
                    ev = s [ 0 ] [ a ];
                }
                same = BH(r, 2 * a) == eu && BH(r, 2 * a + 1) == ev;
            }
        }
        if ( !same ) {
            OOFEM_ERROR("fixed size BH differs from the generic BH matrix (element %d)", e.giveNumber() );
        }
    }

    /// First Piola-Kirchhoff stress P at gp of the deformation gradient F (NF values each) through the cross section
    /// (plane stress, plane strain, or the 3D mode in axisymmetry).
    static void firstPKStress(StructuralCrossSection *cs, const double *F, GaussPoint *gp, TimeStep *tStep, double *P)
    {
        FloatArrayF< NF >vF;
        for ( int k = 0; k < NF; k++ ) {
            vF [ k ] = F [ k ];
        }
        FloatArrayF< NF >vP;
        if constexpr ( NS == 3 ) {
            vP = cs->giveFirstPKStress_PlaneStress(vF, gp, tStep);
        } else if constexpr ( NS == 4 ) {
            vP = cs->giveFirstPKStress_PlaneStrain(vF, gp, tStep);
        } else {
            vP = cs->giveFirstPKStress_3d(vF, gp, tStep);
        }
        for ( int k = 0; k < NF; k++ ) {
            P [ k ] = vP [ k ];
        }
    }

    /// dP/dF at gp (NF x NF, row major into Ap) through the cross section.
    static void firstPKStiffness(StructuralCrossSection *cs, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep,
                                 double *Ap)
    {
        FloatMatrixF< NF, NF >Am;
        if constexpr ( NS == 3 ) {
            Am = cs->giveStiffnessMatrix_dPdF_PlaneStress(rMode, gp, tStep);
        } else if constexpr ( NS == 4 ) {
            Am = cs->giveStiffnessMatrix_dPdF_PlaneStrain(rMode, gp, tStep);
        } else {
            Am = cs->giveStiffnessMatrix_dPdF_3d(rMode, gp, tStep);
        }
        for ( int i = 0; i < NF; i++ ) {
            for ( int j = 0; j < NF; j++ ) {
                Ap [ NF * i + j ] = Am(i, j);
            }
        }
    }

    /**
     * Internal forces f = sum BH^T P dV at large deformations (the second branch of
     * NLStructuralElement::giveInternalForcesVector).
     * @see internalForces for the parameters; with useUpdatedGpRecord 1 the first Piola-Kirchhoff stresses of the
     * material statuses are used.
     */
    template< class DNdxiAt, class CheckAt, class CheckBHAt >
    static void internalForcesF(Structural2DElement &e, FloatArray &answer, const double *u, const double *x,
                                TimeStep *tStep, int useUpdatedGpRecord, const double ( *sc ) [ ND ] [ NN ],
                                DNdxiAt dNdxiAt, CheckAt checkAt, CheckBHAt checkBHAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        double f [ NDOF ];
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ ND ] [ NN ];
            G :: geometry(n, gp->giveWeight(), thickness(e, gp), x, g);
            G :: dNdx(n, g, d);
            const double ( *s ) [ NN ] = rowsBH(sc, d);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, d, shearRow(sc, d), G :: dV(g) );
            FloatMatrix BHg;
            checkBHAt(gp, BHg);
            checkBH(e, BHg, d, s);
#else
            ( void ) checkAt;
            ( void ) checkBHAt;
#endif
            double P [ NF ];
            if ( useUpdatedGpRecord == 1 ) {
                auto status = static_cast< StructuralMaterialStatus * >( cs->giveMaterial(gp)->giveStatus(gp) );
                const FloatArray &st = status->givePVector();
                if ( st.giveSize() == 0 ) {
                    break; // as the generic loop (no stress yet)
                }
                // a material evaluated by its 3D implementation keeps the full P: reduced to the components of the
                // material mode as in the generic loop
                static thread_local FloatArray reduced; // only until the copy (no material call in between)
                const FloatArray *ps = & st;
                if ( NF != 9 && st.giveSize() == 9 ) {
                    StructuralMaterial :: giveReducedVectorForm(reduced, st, gp->giveMaterialMode() );
                    ps = & reduced;
                }
                if ( ps->giveSize() != NF ) {
                    OOFEM_ERROR("first Piola-Kirchhoff stress of the material status has %d components, %d expected (element %d)",
                                ps->giveSize(), NF, e.giveNumber() );
                }
                for ( int k = 0; k < NF; k++ ) {
                    P [ k ] = ( * ps ) [ k ];
                }
            } else {
                double F [ NF ];
                KF :: defGrad(d, s, u, F);
                firstPKStress(cs, F, gp, tStep, P);
            }
            KF :: addForcesF(d, s, P, G :: dV(g), f);
        }
        answer.resize(NDOF);
        for ( int k = 0; k < NDOF; k++ ) {
            answer [ k ] = f [ k ];
        }
    }

    /**
     * The first Piola-Kirchhoff stresses of the deformation gradients at the integration points for the unknowns u,
     * which the material statuses keep (NLStructuralElement::updateInternalState at large deformations).
     * @see internalForces for the parameters.
     */
    template< class DNdxiAt >
    static void updateInternalStateF(Structural2DElement &e, const double *u, const double *x, TimeStep *tStep,
                                     const double ( *sc ) [ ND ] [ NN ], DNdxiAt dNdxiAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ ND ] [ NN ], F [ NF ], P [ NF ];
            G :: geometry(n, gp->giveWeight(), thickness(e, gp), x, g);
            G :: dNdx(n, g, d);
            KF :: defGrad(d, rowsBH(sc, d), u, F);
            firstPKStress(cs, F, gp, tStep, P);
        }
    }

    /**
     * Stiffness K = sum BH^T (dP/dF) BH dV at large deformations (blocks summed over the integration points, see
     * Solid2dFinite::stiffnessF; upper blocks mirrored if the cross section answers isCharacteristicMtrxSymmetric, as
     * the generic loop decides it).
     * @return False if the default integration rule has more than NIPMAX points (then the caller uses the generic
     * loop).
     * @see internalForces for the parameters.
     */
    template< class DNdxiAt, class CheckAt, class CheckBHAt >
    static bool stiffnessF(Structural2DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep,
                           const double *x, const double ( *sc ) [ ND ] [ NN ], DNdxiAt dNdxiAt, CheckAt checkAt,
                           CheckBHAt checkBHAt)
    {
        IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
        const int nip = ir->giveNumberOfIntegrationPoints();
        if ( nip > NIPMAX ) {
            return false;
        }
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        // as the generic loop, not isSymmetric (see Solid3dLoop::stiffnessF)
        const bool symmetric = cs->isCharacteristicMtrxSymmetric(rMode);
        double dN [ NIPMAX ] [ ND ] [ NN ], dV [ NIPMAX ], A [ NIPMAX * NF * NF ];
        for ( int ip = 0; ip < nip; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ];
            G :: geometry(n, gp->giveWeight(), thickness(e, gp), x, g);
            G :: dNdx(n, g, dN [ ip ]);
            dV [ ip ] = G :: dV(g);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, dN [ ip ], shearRow(sc, dN [ ip ]), dV [ ip ]);
            FloatMatrix BHg;
            checkBHAt(gp, BHg);
            checkBH(e, BHg, dN [ ip ], rowsBH(sc, dN [ ip ]) );
#else
            ( void ) checkAt;
            ( void ) checkBHAt;
#endif
            firstPKStiffness(cs, rMode, gp, tStep, A + NF * NF * ip);
        }
        double Kb [ NDOF * NDOF ];
        if constexpr ( ReducedBH ) {
            KF :: template stiffnessF< NIPMAX, true >(nip, dN, sc, dV, A, symmetric, Kb);
        } else {
            KF :: template stiffnessF< NIPMAX, false, double >(nip, dN, nullptr, dV, A, symmetric, Kb);
        }
        answer.resize(NDOF, NDOF);
        for ( int i = 0; i < NDOF; i++ ) {
            for ( int j = 0; j < NDOF; j++ ) {
                answer(i, j) = Kb [ i * NDOF + j ];
            }
        }
        return true;
    }
};


/**
 * The fixed size loops of a 2D element (see Structural2DElement::giveSmallStrainLoop), called by Structural2DElement
 * for one integration rule: small strains, and large deformations in the total Lagrangian formulation (the *F
 * methods; the rows of BH as the element's computeBHmatrixAt, see Solid2dLoop::ReducedBH).
 */
class Solid2dSmallStrainLoop
{
public:
    virtual ~Solid2dSmallStrainLoop() { }
    /// Internal forces (see Solid2dLoop::internalForces).
    virtual void internalForces(Structural2DElement &e, FloatArray &answer, TimeStep *tStep,
                                int useUpdatedGpRecord) const = 0;
    /// Stiffness (see Solid2dLoop::stiffness); false if not evaluated (then the generic loop is used).
    virtual bool stiffness(Structural2DElement &e, FloatMatrix &answer, MatResponseMode rMode,
                           TimeStep *tStep) const = 0;
    /// Strains and stresses of the integration points (see Solid2dLoop::updateInternalState).
    virtual void updateInternalState(Structural2DElement &e, TimeStep *tStep) const = 0;
    /// Whether the shear (and hoop) rows of B are taken at the element center (the ReducedShear variant).
    virtual bool hasReducedShear() const = 0;
    /// Internal forces at large deformations (see Solid2dLoop::internalForcesF).
    virtual void internalForcesF(Structural2DElement &e, FloatArray &answer, TimeStep *tStep,
                                 int useUpdatedGpRecord) const = 0;
    /// Stiffness at large deformations (see Solid2dLoop::stiffnessF); false if not evaluated (then the generic loop
    /// is used).
    virtual bool stiffnessF(Structural2DElement &e, FloatMatrix &answer, MatResponseMode rMode,
                            TimeStep *tStep) const = 0;
    /// First Piola-Kirchhoff stresses of the integration points (see Solid2dLoop::updateInternalStateF).
    virtual void updateInternalStateF(Structural2DElement &e, TimeStep *tStep) const = 0;
};


/**
 * The fixed size loops (Solid2dLoop) of an element with the geometry G, NS strain components and the
 * interpolation Interp, which gives dN/dxi at the integration points (its static evaldNdxi). An element returns one
 * (a static object) from Structural2DElement::giveSmallStrainLoop.
 *
 * ReducedShear: the shear row of B takes dN/dx at the element center (natural coordinates 0, 0), as PlaneStress2d
 * with PlaneStress2d_reducedShearIntegration (in axisymmetry also the hoop row N / r: L4Axisymm, Q4Axisymm with the
 * reduced integration); they are evaluated once per element call.
 */
template< class G, int NS, class Interp, bool ReducedShear = false >
class Solid2dLoopFor : public Solid2dSmallStrainLoop
{
    typedef Solid2dLoop< G, NS, ReducedShear >L;

    /**
     * Shape data of the interpolation at the natural coordinates xi, eta: dN/dxi (not used by Tri3Geometry), and in
     * axisymmetry the shape functions N as the third row.
     */
    static void dNdxiAtCoords(double xi, double eta, typename L :: DNdxi &n)
    {
        auto d = Interp :: evaldNdxi(FloatArrayF< 2 > { xi, eta });
        for ( int i = 0; i < 2; i++ ) {
            for ( int a = 0; a < L :: NN; a++ ) {
                n [ i ] [ a ] = d(i, a);
            }
        }
        if constexpr ( L :: ND == 3 ) {
            auto N = Interp :: evalN(FloatArrayF< 2 > { xi, eta });
            for ( int a = 0; a < L :: NN; a++ ) {
                n [ 2 ] [ a ] = N [ a ];
            }
        }
    }

    /// dN/dxi of the interpolation at gp.
    static void dNdxiAt(GaussPoint *gp, typename L :: DNdxi &n)
    {
        const FloatArray &lc = gp->giveNaturalCoordinates();
        dNdxiAtCoords(lc [ 0 ], lc [ 1 ], n);
    }

    /**
     * dN/dx for the shear row of B (in axisymmetry also N / r for the hoop row) into sc with the reduced integration
     * (the steps of the interpolation's evaldNdx at the center, as the element's computeBmatrixAt), and returns &sc;
     * nullptr otherwise (not used).
     */
    typedef double ShearDerivatives[ L :: ND ] [ L :: NN ];
    static const ShearDerivatives *shearDerivatives(const double *x, ShearDerivatives &sc)
    {
        if constexpr ( ReducedShear ) {
            typename L :: DNdxi n;
            dNdxiAtCoords(0., 0., n);
            double g [ L :: NGEO ];
            G :: geometry(n, 1., 1., x, g); // weight and thickness: only dN/dx is used
            G :: dNdx(n, g, sc);
            return & sc;
        } else {
            ( void ) x;
            ( void ) sc;
            return nullptr;
        }
    }

    /**
     * The element unknowns minus the initial displacements into u (NDOF values). A local copy for each call: the
     * material may evaluate other elements with this loop on the same thread (FE2: the RVE), which would overwrite a
     * shared buffer between the integration points.
     */
    static void unknowns(Structural2DElement &e, TimeStep *tStep, double *u)
    {
        static thread_local FloatArray v; // only until the copy (no material call in between)
        e.computeVectorOf(VM_Total, tStep, v);
        if ( e.initialDisplacements ) {
            v.subtract(* e.initialDisplacements);
        }
        if ( v.giveSize() != L :: NDOF ) {
            OOFEM_ERROR("element %d has %d unknowns, %d expected", e.giveNumber(), v.giveSize(), L :: NDOF);
        }
        for ( int k = 0; k < L :: NDOF; k++ ) {
            u [ k ] = v [ k ];
        }
    }

    /// The generic B matrix and volume at gp (for the Debug check of Solid2dLoop).
    static auto checkAt(Structural2DElement &e)
    {
        return [ &e ] (GaussPoint *gp, FloatMatrix &B, double &dV) {
                   e.computeBmatrixAt(gp, B, 1, ALL_STRAINS);
                   dV = e.computeVolumeAround(gp);
               };
    }

    /// The generic BH matrix at gp (for the Debug check of the large deformation functions of Solid2dLoop).
    static auto checkBHAt(Structural2DElement &e)
    {
        return [ &e ] (GaussPoint *gp, FloatMatrix &BH) {
                   e.computeBHmatrixAt(gp, BH);
               };
    }

public:
    bool hasReducedShear() const override { return ReducedShear; }

    void internalForces(Structural2DElement &e, FloatArray &answer, TimeStep *tStep,
                        int useUpdatedGpRecord) const override
    {
        double u [ L :: NDOF ];
        unknowns(e, tStep, u);
        double x [ 2 * L :: NN ];
        L :: nodeCoordinates(e, x);
        ShearDerivatives sc;
        L :: internalForces(e, answer, u, x, tStep, useUpdatedGpRecord, e.hasMaterialOrientation(), shearDerivatives(x, sc),
                            dNdxiAt, checkAt(e) );
    }

    bool stiffness(Structural2DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) const override
    {
        double x [ 2 * L :: NN ];
        L :: nodeCoordinates(e, x);
        ShearDerivatives sc;
        return L :: stiffness(e, answer, rMode, tStep, x, e.hasMaterialOrientation(), shearDerivatives(x, sc), dNdxiAt, checkAt(e) );
    }

    void updateInternalState(Structural2DElement &e, TimeStep *tStep) const override
    {
        const bool active = e.isActivated(tStep);
        double u [ L :: NDOF ];
        if ( active ) {
            unknowns(e, tStep, u);
        }
        double x [ 2 * L :: NN ];
        L :: nodeCoordinates(e, x);
        ShearDerivatives sc;
        L :: updateInternalState(e, u, x, tStep, active, e.hasMaterialOrientation(), shearDerivatives(x, sc), dNdxiAt);
    }

    void internalForcesF(Structural2DElement &e, FloatArray &answer, TimeStep *tStep,
                         int useUpdatedGpRecord) const override
    {
        double u [ L :: NDOF ] = { };
        if ( useUpdatedGpRecord != 1 ) {
            unknowns(e, tStep, u); // not needed with the stresses of the statuses
        }
        double x [ 2 * L :: NN ];
        L :: nodeCoordinates(e, x);
        ShearDerivatives sc;
        L :: internalForcesF(e, answer, u, x, tStep, useUpdatedGpRecord, shearDerivatives(x, sc), dNdxiAt, checkAt(e),
                             checkBHAt(e) );
    }

    bool stiffnessF(Structural2DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) const override
    {
        double x [ 2 * L :: NN ];
        L :: nodeCoordinates(e, x);
        ShearDerivatives sc;
        return L :: stiffnessF(e, answer, rMode, tStep, x, shearDerivatives(x, sc), dNdxiAt, checkAt(e), checkBHAt(e) );
    }

    void updateInternalStateF(Structural2DElement &e, TimeStep *tStep) const override
    {
        // the deformation gradient also of an inactive element (as NLStructuralElement::updateInternalState)
        double u [ L :: NDOF ];
        unknowns(e, tStep, u);
        double x [ 2 * L :: NN ];
        L :: nodeCoordinates(e, x);
        ShearDerivatives sc;
        L :: updateInternalStateF(e, u, x, tStep, shearDerivatives(x, sc), dNdxiAt);
    }
};
} // end namespace oofem
#endif // solid2dloop_h
