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


#ifndef solid3dloop_h
#define solid3dloop_h

#include "sm/Elements/elementtraits.h"
#include "sm/Elements/structural3delement.h"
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
 * The loops of a 3D solid element over its integration points (internal forces and stiffness, the
 * NLStructuralElement loops with nlGeometry == 0, and with nlGeometry == 1 in the total Lagrangian formulation: the *F
 * functions, F = I + BH u, the first Piola-Kirchhoff stress and dP/dF), with fixed size arrays and the geometry G (IsoGeometry3d,
 * Tet4Geometry, src/core/batch/elementgeometry.h) and kinematics Solid3d<G::NN> of src/sm/Elements/elementtraits.h,
 * evaluated with double: the same functions as the batched path (Solid3dBatch) evaluates with Lanes, so the results of
 * both are the same. They differ from the generic loops (dense B products) only by rounding; the geometry (dN/dx, dV)
 * is exactly that of the generic loops (checked in Debug builds).
 *
 * The material is called through the cross section with fixed size arrays (giveRealStress_3d, giveStiffnessMatrix_3d;
 * at large deformations giveFirstPKStress_3d, giveStiffnessMatrix_dPdF_3d);
 * with a material orientation (StructuralElement::hasMaterialOrientation) through the element (computeStressVector,
 * computeConstitutiveMatrixAt), which rotates the strains, stresses and stiffness.
 *
 * An element uses them for the cases they cover (small strains or large deformations without the updated Lagrangian
 * formulation, one integration rule for the stiffness, the B and BH matrices of Structural3DElement) and keeps the
 * generic loops for the others.
 */
template< class G >
struct Solid3dLoop {
    static constexpr int NN = G :: NN, NDOF = 3 * NN, NGEO = G :: NGEO;
    /// Largest number of integration points of the stiffness (its arrays are on the stack).
    static constexpr int NIPMAX = 64;
    typedef Solid3d< NN >K;
    typedef typename G :: DNdxi DNdxi;

    /// Node coordinates of the element (x, y, z of node 1, node 2, ...; as FEIElementGeometryWrapper gives them).
    static void nodeCoordinates(Element &e, double *x)
    {
        for ( int a = 0; a < NN; a++ ) {
            const auto &c = e.giveNode(a + 1)->giveCoordinates();
            for ( int j = 0; j < 3; j++ ) {
                x [ 3 * a + j ] = c [ j ];
            }
        }
    }

    /**
     * Debug check of dN/dx and dV against the generic B matrix and volume (exact equality: the same steps are
     * evaluated). Stops with an error if they differ.
     */
    static void check(const Element &e, const FloatMatrix &B, double dVgeneric, const double d [ 3 ] [ NN ], double dV)
    {
        bool same = B.giveNumberOfRows() == 6 && B.giveNumberOfColumns() == NDOF && dVgeneric == dV;
        for ( int a = 0; same && a < NN; a++ ) {
            const double dx = d [ 0 ] [ a ], dy = d [ 1 ] [ a ], dz = d [ 2 ] [ a ];
            const int u = 3 * a + 1, v = 3 * a + 2, w = 3 * a + 3;
            same = B.at(1, u) == dx && B.at(2, v) == dy && B.at(3, w) == dz &&
                   B.at(4, v) == dz && B.at(4, w) == dy && B.at(5, u) == dz && B.at(5, w) == dx &&
                   B.at(6, u) == dy && B.at(6, v) == dx;
        }
        if ( !same ) {
            OOFEM_ERROR("fixed size dN/dx or volume differs from the generic B matrix (element %d)", e.giveNumber() );
        }
    }

    /**
     * Whether the material stiffness at gp is symmetric (then the element stiffness is assembled from its upper
     * blocks, see Solid3d::stiffness). A SimpleCrossSection without its own material number answers false whatever
     * the material ("bet false", it does not know the material of the element); the material of the integration point
     * is asked then, as the batched path does (MaterialKernel::computeStiffness), so that both assemble the same
     * matrix.
     */
    static bool isSymmetric(StructuralCrossSection *cs, GaussPoint *gp, MatResponseMode rMode)
    {
        if ( dynamic_cast< SimpleCrossSection * >( cs ) ) {
            return cs->giveMaterial(gp)->isCharacteristicMtrxSymmetric(rMode);
        }
        return cs->isCharacteristicMtrxSymmetric(rMode);
    }

    /**
     * Stresses sig at gp from the strains eps (6 values each): through the cross section, or with a material
     * orientation through the element (Structural3DElement::computeStressVector, which rotates them).
     */
    static void stress(Structural3DElement &e, StructuralCrossSection *cs, const double *eps, GaussPoint *gp,
                       TimeStep *tStep, bool matRotation, double *sig)
    {
        if ( !matRotation ) {
            const FloatArrayF< 6 >strain { eps [ 0 ], eps [ 1 ], eps [ 2 ], eps [ 3 ], eps [ 4 ], eps [ 5 ] };
            auto s = cs->giveRealStress_3d(strain, gp, tStep);
            for ( int k = 0; k < 6; k++ ) {
                sig [ k ] = s [ k ];
            }
        } else {
            // local (rare case): the material may evaluate other elements with this loop on the same thread (FE2)
            FloatArray ea(6), sa;
            for ( int k = 0; k < 6; k++ ) {
                ea [ k ] = eps [ k ];
            }
            e.computeStressVector(sa, ea, gp, tStep);
            for ( int k = 0; k < 6; k++ ) {
                sig [ k ] = sa [ k ];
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
     * @param dNdxiAt Callable (GaussPoint *gp, DNdxi &n) giving dN/dxi at gp.
     * @param checkAt Callable (GaussPoint *gp, FloatMatrix &B, double &dV) giving the generic B and volume, called
     * only in Debug builds (see check).
     */
    template< class DNdxiAt, class CheckAt >
    static void internalForces(Structural3DElement &e, FloatArray &answer, const double *u, const double *x,
                               TimeStep *tStep, int useUpdatedGpRecord, bool matRotation, DNdxiAt dNdxiAt,
                               CheckAt checkAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        double f [ NDOF ];
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ 3 ] [ NN ];
            G :: geometry(n, gp->giveWeight(), x, g);
            G :: dNdx(n, g, d);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, d, G :: dV(g) );
#else
            ( void ) checkAt;
#endif
            double sig [ 6 ];
            if ( useUpdatedGpRecord == 1 ) {
                auto status = static_cast< StructuralMaterialStatus * >( cs->giveMaterial(gp)->giveStatus(gp) );
                // with a material orientation the status keeps the stress in the material axes: rotated by the element
                FloatArray rotated;
                if ( matRotation ) {
                    e.giveStatusStressVector(rotated, gp);
                }
                const FloatArray &s = matRotation ? rotated : status->giveStressVector();
                if ( s.giveSize() == 0 ) {
                    break; // as the generic loop (no stress yet)
                }
                for ( int k = 0; k < 6; k++ ) {
                    sig [ k ] = s [ k ];
                }
            } else {
                double eps [ 6 ];
                K :: strain(d, u, eps);
                stress(e, cs, eps, gp, tStep, matRotation, sig);
            }
            K :: addForces(d, sig, G :: dV(g), f);
        }
        answer.resize(NDOF);
        for ( int k = 0; k < NDOF; k++ ) {
            answer [ k ] = f [ k ];
        }
    }

    /**
     * The strains and stresses at the integration points for the unknowns u, which the material statuses keep (the
     * update of StructuralElement::updateInternalState, with the strains of these kinematics, so that the statuses
     * hold the state of the internal forces).
     * @param active Whether the element is active (an inactive one has zero strains, as in
     * StructuralElement::computeStrainVector).
     * @see internalForces for the other parameters.
     */
    template< class DNdxiAt >
    static void updateInternalState(Structural3DElement &e, const double *u, const double *x, TimeStep *tStep,
                                    bool active, bool matRotation, DNdxiAt dNdxiAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ 3 ] [ NN ], eps [ 6 ], sig [ 6 ];
            G :: geometry(n, gp->giveWeight(), x, g);
            G :: dNdx(n, g, d);
            if ( active ) {
                K :: strain(d, u, eps);
            } else {
                for ( int k = 0; k < 6; k++ ) {
                    eps [ k ] = 0.;
                }
            }
            stress(e, cs, eps, gp, tStep, matRotation, sig);
        }
    }

    /**
     * Stiffness K = sum B^T D B dV (blocks summed over the integration points, see Solid3d::stiffness).
     * @return False if the default integration rule has more than NIPMAX points (then the caller uses the generic
     * loop).
     * @see internalForces for the parameters.
     */
    template< class DNdxiAt, class CheckAt >
    static bool stiffness(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep,
                          const double *x, bool matRotation, DNdxiAt dNdxiAt, CheckAt checkAt)
    {
        IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
        const int nip = ir->giveNumberOfIntegrationPoints();
        if ( nip > NIPMAX ) {
            return false;
        }
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        const bool symmetric = isSymmetric(cs, ir->getIntegrationPoint(0), rMode);
        double dN [ NIPMAX ] [ 3 ] [ NN ], dV [ NIPMAX ], D [ NIPMAX * 36 ];
        for ( int ip = 0; ip < nip; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ];
            G :: geometry(n, gp->giveWeight(), x, g);
            G :: dNdx(n, g, dN [ ip ]);
            dV [ ip ] = G :: dV(g);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, dN [ ip ], dV [ ip ]);
#else
            ( void ) checkAt;
#endif
            double *Dp = D + 36 * ip;
            if ( !matRotation ) {
                auto Dm = cs->giveStiffnessMatrix_3d(rMode, gp, tStep);
                for ( int i = 0; i < 6; i++ ) {
                    for ( int j = 0; j < 6; j++ ) {
                        Dp [ 6 * i + j ] = Dm(i, j);
                    }
                }
            } else {
                FloatMatrix Dg; // local: see stress
                e.computeConstitutiveMatrixAt(Dg, rMode, gp, tStep);
                for ( int i = 0; i < 6; i++ ) {
                    for ( int j = 0; j < 6; j++ ) {
                        Dp [ 6 * i + j ] = Dg(i, j);
                    }
                }
            }
        }
        double Kb [ NDOF * NDOF ];
        K :: template stiffness< NIPMAX >(nip, dN, dV, D, symmetric, Kb);
        answer.resize(NDOF, NDOF);
        for ( int i = 0; i < NDOF; i++ ) {
            for ( int j = 0; j < NDOF; j++ ) {
                answer(i, j) = Kb [ i * NDOF + j ];
            }
        }
        return true;
    }

    // --- large deformations (nlGeometry 1, total Lagrangian; a material orientation is refused at input) ---

    /// First Piola-Kirchhoff stress P at gp of the deformation gradient F (9 values each) through the cross section.
    static void firstPKStress(StructuralCrossSection *cs, const double *F, GaussPoint *gp, TimeStep *tStep, double *P)
    {
        FloatArrayF< 9 >vF;
        for ( int k = 0; k < 9; k++ ) {
            vF [ k ] = F [ k ];
        }
        auto vP = cs->giveFirstPKStress_3d(vF, gp, tStep);
        for ( int k = 0; k < 9; k++ ) {
            P [ k ] = vP [ k ];
        }
    }

    /**
     * Internal forces f = sum BH^T P dV at large deformations (the second branch of
     * NLStructuralElement::giveInternalForcesVector).
     * @see internalForces for the parameters; with useUpdatedGpRecord 1 the first Piola-Kirchhoff stresses of the
     * material statuses are used.
     */
    template< class DNdxiAt, class CheckAt >
    static void internalForcesF(Structural3DElement &e, FloatArray &answer, const double *u, const double *x,
                                TimeStep *tStep, int useUpdatedGpRecord, DNdxiAt dNdxiAt, CheckAt checkAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        double f [ NDOF ];
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ 3 ] [ NN ];
            G :: geometry(n, gp->giveWeight(), x, g);
            G :: dNdx(n, g, d);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, d, G :: dV(g) );
#else
            ( void ) checkAt;
#endif
            double P [ 9 ];
            if ( useUpdatedGpRecord == 1 ) {
                auto status = static_cast< StructuralMaterialStatus * >( cs->giveMaterial(gp)->giveStatus(gp) );
                const FloatArray &s = status->givePVector();
                if ( s.giveSize() == 0 ) {
                    break; // as the generic loop (no stress yet)
                }
                for ( int k = 0; k < 9; k++ ) {
                    P [ k ] = s [ k ];
                }
            } else {
                double F [ 9 ];
                K :: defGrad(d, u, F);
                firstPKStress(cs, F, gp, tStep, P);
            }
            K :: addForcesF(d, P, G :: dV(g), f);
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
    static void updateInternalStateF(Structural3DElement &e, const double *u, const double *x, TimeStep *tStep,
                                     DNdxiAt dNdxiAt)
    {
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ], d [ 3 ] [ NN ], F [ 9 ], P [ 9 ];
            G :: geometry(n, gp->giveWeight(), x, g);
            G :: dNdx(n, g, d);
            K :: defGrad(d, u, F);
            firstPKStress(cs, F, gp, tStep, P);
        }
    }

    /**
     * Stiffness K = sum BH^T (dP/dF) BH dV at large deformations (blocks summed over the integration points, see
     * Solid3d::stiffnessF; upper blocks mirrored if the cross section answers isCharacteristicMtrxSymmetric).
     * @return False if the default integration rule has more than NIPMAX points (then the caller uses the generic
     * loop).
     * @see internalForces for the parameters.
     */
    template< class DNdxiAt, class CheckAt >
    static bool stiffnessF(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep,
                           const double *x, DNdxiAt dNdxiAt, CheckAt checkAt)
    {
        IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
        const int nip = ir->giveNumberOfIntegrationPoints();
        if ( nip > NIPMAX ) {
            return false;
        }
        StructuralCrossSection *cs = e.giveStructuralCrossSection();
        // the symmetry decided as by the generic loop (cs->isCharacteristicMtrxSymmetric: a SimpleCrossSection
        // without its own material number answers false, the full matrix), not as the small strain loop, which
        // follows the batched path (isSymmetric): materials keeping the default symmetric flag may give a
        // nonsymmetric dP/dF (user materials)
        const bool symmetric = cs->isCharacteristicMtrxSymmetric(rMode);
        double dN [ NIPMAX ] [ 3 ] [ NN ], dV [ NIPMAX ], A [ NIPMAX * 81 ];
        for ( int ip = 0; ip < nip; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            DNdxi n;
            dNdxiAt(gp, n);
            double g [ NGEO ];
            G :: geometry(n, gp->giveWeight(), x, g);
            G :: dNdx(n, g, dN [ ip ]);
            dV [ ip ] = G :: dV(g);
#ifdef DEBUG
            FloatMatrix Bg;
            double dVg;
            checkAt(gp, Bg, dVg);
            check(e, Bg, dVg, dN [ ip ], dV [ ip ]);
#else
            ( void ) checkAt;
#endif
            auto Am = cs->giveStiffnessMatrix_dPdF_3d(rMode, gp, tStep);
            double *Ap = A + 81 * ip;
            for ( int i = 0; i < 9; i++ ) {
                for ( int j = 0; j < 9; j++ ) {
                    Ap [ 9 * i + j ] = Am(i, j);
                }
            }
        }
        double Kb [ NDOF * NDOF ];
        K :: template stiffnessF< NIPMAX >(nip, dN, dV, A, symmetric, Kb);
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
 * The fixed size loops of an element (see Structural3DElement::giveSmallStrainLoop), called by Structural3DElement
 * for one integration rule: small strains, and large deformations in the total Lagrangian formulation (the *F
 * methods).
 */
class Solid3dSmallStrainLoop
{
public:
    virtual ~Solid3dSmallStrainLoop() { }
    /// Internal forces (see Solid3dLoop::internalForces).
    virtual void internalForces(Structural3DElement &e, FloatArray &answer, TimeStep *tStep,
                                int useUpdatedGpRecord) const = 0;
    /// Stiffness (see Solid3dLoop::stiffness); false if not evaluated (then the generic loop is used).
    virtual bool stiffness(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode,
                           TimeStep *tStep) const = 0;
    /// Strains and stresses of the integration points (see Solid3dLoop::updateInternalState).
    virtual void updateInternalState(Structural3DElement &e, TimeStep *tStep) const = 0;
    /// Internal forces at large deformations (see Solid3dLoop::internalForcesF).
    virtual void internalForcesF(Structural3DElement &e, FloatArray &answer, TimeStep *tStep,
                                 int useUpdatedGpRecord) const = 0;
    /// Stiffness at large deformations (see Solid3dLoop::stiffnessF); false if not evaluated (then the generic loop
    /// is used).
    virtual bool stiffnessF(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode,
                            TimeStep *tStep) const = 0;
    /// First Piola-Kirchhoff stresses of the integration points (see Solid3dLoop::updateInternalStateF).
    virtual void updateInternalStateF(Structural3DElement &e, TimeStep *tStep) const = 0;
};


/**
 * The fixed size loops (Solid3dLoop) of an element with the geometry G and the interpolation Interp,
 * which gives dN/dxi at the integration points (its static evaldNdxi). An element returns one (a static object) from
 * Structural3DElement::giveSmallStrainLoop.
 */
template< class G, class Interp >
class Solid3dLoopFor : public Solid3dSmallStrainLoop
{
    typedef Solid3dLoop< G >L;

    /// dN/dxi of the interpolation at gp (not used by Tet4Geometry).
    static void dNdxiAt(GaussPoint *gp, typename L :: DNdxi &n)
    {
        const FloatArray &lc = gp->giveNaturalCoordinates();
        auto d = Interp :: evaldNdxi(FloatArrayF< 3 > { lc [ 0 ], lc [ 1 ], lc [ 2 ] });
        for ( int i = 0; i < 3; i++ ) {
            for ( int a = 0; a < L :: NN; a++ ) {
                n [ i ] [ a ] = d(i, a);
            }
        }
    }

    /// Node coordinates; for the linear tetrahedron with the check of FEI3dTetLin::evaldNdx (negative volume).
    static void coordinates(Structural3DElement &e, double *x)
    {
        L :: nodeCoordinates(e, x);
        if constexpr ( std :: is_same< G, Tet4Geometry > :: value ) {
            if ( Tet4Geometry :: detJ(x) <= 0. ) {
                OOFEM_ERROR("negative volume");
            }
        }
    }

    /**
     * The element unknowns minus the initial displacements into u (NDOF values). A local copy for each call: the
     * material may evaluate other elements with this loop on the same thread (FE2: the RVE), which would overwrite a
     * shared buffer between the integration points.
     */
    static void unknowns(Structural3DElement &e, TimeStep *tStep, double *u)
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

    /// The generic B matrix and volume at gp (for the Debug check of Solid3dLoop).
    static auto checkAt(Structural3DElement &e)
    {
        return [ &e ] (GaussPoint *gp, FloatMatrix &B, double &dV) {
                   e.computeBmatrixAt(gp, B, 1, ALL_STRAINS);
                   dV = e.computeVolumeAround(gp);
               };
    }

public:
    void internalForces(Structural3DElement &e, FloatArray &answer, TimeStep *tStep,
                        int useUpdatedGpRecord) const override
    {
        double u [ L :: NDOF ];
        unknowns(e, tStep, u);
        double x [ 3 * L :: NN ];
        coordinates(e, x);
        L :: internalForces(e, answer, u, x, tStep, useUpdatedGpRecord, e.hasMaterialOrientation(), dNdxiAt, checkAt(e) );
    }

    bool stiffness(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) const override
    {
        double x [ 3 * L :: NN ];
        coordinates(e, x);
        return L :: stiffness(e, answer, rMode, tStep, x, e.hasMaterialOrientation(), dNdxiAt, checkAt(e) );
    }

    void updateInternalState(Structural3DElement &e, TimeStep *tStep) const override
    {
        const bool active = e.isActivated(tStep);
        double u [ L :: NDOF ];
        if ( active ) {
            unknowns(e, tStep, u);
        }
        double x [ 3 * L :: NN ];
        coordinates(e, x);
        L :: updateInternalState(e, u, x, tStep, active, e.hasMaterialOrientation(), dNdxiAt);
    }

    void internalForcesF(Structural3DElement &e, FloatArray &answer, TimeStep *tStep,
                         int useUpdatedGpRecord) const override
    {
        double u [ L :: NDOF ] = { };
        if ( useUpdatedGpRecord != 1 ) {
            unknowns(e, tStep, u); // not needed with the stresses of the statuses
        }
        double x [ 3 * L :: NN ];
        coordinates(e, x);
        L :: internalForcesF(e, answer, u, x, tStep, useUpdatedGpRecord, dNdxiAt, checkAt(e) );
    }

    bool stiffnessF(Structural3DElement &e, FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) const override
    {
        double x [ 3 * L :: NN ];
        coordinates(e, x);
        return L :: stiffnessF(e, answer, rMode, tStep, x, dNdxiAt, checkAt(e) );
    }

    void updateInternalStateF(Structural3DElement &e, TimeStep *tStep) const override
    {
        // the deformation gradient also of an inactive element (as NLStructuralElement::updateInternalState)
        double u [ L :: NDOF ];
        unknowns(e, tStep, u);
        double x [ 3 * L :: NN ];
        coordinates(e, x);
        L :: updateInternalStateF(e, u, x, tStep, dNdxiAt);
    }
};
} // end namespace oofem
#endif // solid3dloop_h
