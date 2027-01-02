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

#include "sm/Elements/Shells/mitc4.h"
#include "sm/Materials/structuralms.h"
#include "sm/Materials/structuralmaterial.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "fei2dquadlin.h"
#include "node.h"
#include "material.h"
#include "crosssection.h"
#include "gausspoint.h"
#include "sm/CrossSections/variablecrosssection.h"
#include "gaussintegrationrule.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "floatmatrixf.h"
#include "floatarrayf.h"
#include "intarray.h"
#include "load.h"
#include "boundaryload.h"
#include "mathfem.h"
#include "contextioerr.h"
#include "datastream.h"
#include "classfactory.h"
#include "connectivitytable.h"
#include "parametermanager.h"
#include "dynamicinputrecord.h"

#include <cmath>
#include <limits>
#include "paramkey.h"

#include <algorithm>
#include <utility>
#include <vector>


#ifdef __OOFEG
 #include "node.h"
 #include "oofeggraphiccontext.h"
 #include "connectivitytable.h"
#endif


namespace oofem {
REGISTER_Element(MITC4Shell);
ParamKey MITC4Shell::IPK_MITC4Shell_nipZ("nipz");
ParamKey MITC4Shell::IPK_MITC4Shell_directorType("directortype");

FEI2dQuadLin MITC4Shell::interp_lin(1, 2);

namespace {
/// The natural coordinates (r1, r2) of the nodes of the element (the node order of FEI2dQuadLin).
const FloatArray &giveNodeNaturalCoordinates(int k)
{
    static const FloatArray c[ 4 ] = { FloatArray::fromIniList({ 1., 1. }), FloatArray::fromIniList({ -1., 1. }),
                                       FloatArray::fromIniList({ -1., -1. }), FloatArray::fromIniList({ 1., -1. }) };
    return c [ k ];
}
}

MITC4Shell::MITC4Shell(int n, Domain *aDomain) :
    StructuralElement(n, aDomain), ZZNodalRecoveryModelInterface(this),
    SPRNodalRecoveryModelInterface(), SpatialLocalizerInterface(this),
    nPointsXY(4),
    nPointsZ(2)
{
    numberOfDofMans = 4;
    // the value of nip (the in-plane points, read by Element and written to the record), not the total number of
    // points: that depends on nipz and, for a layered cross section, on its layers (see computeGaussPoints)
    numberOfGaussPoints = nPointsXY;
    directorType = 0; // default
}


FEInterpolation *
MITC4Shell::giveInterpolation() const { return & interp_lin; }


FEInterpolation *
MITC4Shell::giveInterpolation(DofIDItem id) const
{
    return & interp_lin;
}


Interface *
MITC4Shell::giveInterface(InterfaceType interface)
{
    if ( interface == ZZNodalRecoveryModelInterfaceType ) {
        return static_cast< ZZNodalRecoveryModelInterface * >( this );
    } else if ( interface == SPRNodalRecoveryModelInterfaceType ) {
        return static_cast< SPRNodalRecoveryModelInterface * >( this );
    } else if ( interface == NodalAveragingRecoveryModelInterfaceType ) {
        return static_cast< NodalAveragingRecoveryModelInterface * >( this );
    } else if ( interface == SpatialLocalizerInterfaceType ) {
        return static_cast< SpatialLocalizerInterface * >( this );
    }

    return nullptr;
}


void
MITC4Shell::SPRNodalRecoveryMI_giveSPRAssemblyPoints(IntArray &pap)
{
    pap.resize(numberOfDofMans);
    for ( int i = 1; i <= numberOfDofMans; i++ ) {
        pap.at(i) = this->giveNode(i)->giveNumber();
    }
}


void
MITC4Shell::SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(IntArray &answer, int pap)
{
    int found = 0;
    answer.resize(1);

    for ( int i = 1; i <= numberOfDofMans; i++ ) {
        if ( this->giveNode(i)->giveNumber() == pap ) {
            found = 1;
        }
    }

    if ( found ) {
        answer.at(1) = pap;
    } else {
        OOFEM_ERROR("unknown node number %d", pap);
    }
}


int
MITC4Shell::SPRNodalRecoveryMI_giveNumberOfIP()
{
    return this->giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints();
}


SPRPatchType
MITC4Shell::SPRNodalRecoveryMI_givePatchType()
{
    return SPRPatchType_3dBiLin;
}


void
MITC4Shell::SPRNodalRecoveryMI_computeIPGlobalCoordinates(Coordinates &answer, Element *element, GaussPoint *gp)
{
    const auto &lc = gp->giveNaturalCoordinates();
    this->computeGlobalCoordinates(answer, Vec2(lc.at(1), lc.at(2) ) );
}


void
MITC4Shell::saveContext(DataStream &stream, ContextMode mode)
{
    StructuralElement::saveContext(stream, mode);
    // the coefficient of the spring of drilltype 1, computed once (giveDrillCoeff)
    if ( !stream.write(drillCoeff) ) {
        THROW_CIOERR(CIO_IOERR);
    }
}


void
MITC4Shell::restoreContext(DataStream &stream, ContextMode mode)
{
    StructuralElement::restoreContext(stream, mode);
    if ( !stream.read(drillCoeff) ) {
        THROW_CIOERR(CIO_IOERR);
    }
}


void
MITC4Shell::computeGaussPoints()
{
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 10);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], nPointsXY, nPointsZ, this);
    }
}


std::array< FloatArrayF< 3 >, 4 >
MITC4Shell::giveDirectorVectors()
{
    if ( directorType == 0 ) { // normal to the midplane
        auto e = this->computeLocalBaseVectors();
        return { e [ 2 ], e [ 2 ], e [ 2 ], e [ 2 ] };
    } else if ( directorType == 1 ) {          // nodal average
        int csNum = this->giveCrossSection()->giveNumber();
        std::array< FloatArrayF< 3 >, 4 >directors;

        IntArray neighbours;
        ConnectivityTable *conTable = this->giveDomain()->giveConnectivityTable();
        IntArray node(1);

        for ( int i = 1; i <= 4; i++ ) {
            FloatArrayF< 3 >nodeDir;
            node.at(1) = this->giveNode(i)->giveNumber();
            conTable->giveNodeNeighbourList(neighbours, node);

            for ( int j = 1; j <= neighbours.giveSize(); j++ ) {
                auto neighbour = dynamic_cast< MITC4Shell * >( this->giveDomain()->giveElement(neighbours.at(j) ) );
                if ( neighbour ) {
                    if ( neighbour->giveCrossSection()->giveNumber() == csNum ) {
                        auto e = neighbour->computeLocalBaseVectors();
                        nodeDir += e [ 2 ];
                    }
                }
            }
            directors [ i-1 ] = normalize(nodeDir);
        }
        return directors;
    } else if ( directorType == 2 ) {          // specified at crosssection
        // asked at the natural coordinates of the nodes, as the thickness (see giveThickness)
        std::array< FloatArrayF< 3 >, 4 >V;
        for ( int i = 0; i < 4; ++i ) {
            const auto &c = giveNodeNaturalCoordinates(i);
            FloatArrayF< 3 >v = {
                this->giveCrossSection()->give(CS_DirectorVectorX, c, this, true),
                this->giveCrossSection()->give(CS_DirectorVectorY, c, this, true),
                this->giveCrossSection()->give(CS_DirectorVectorZ, c, this, true),
            };
            V [ i ] = normalize(v);
        }
        return V;
    } else {
        throw std::runtime_error("Unsupported directorType");
    }
}


std::array< FloatArrayF< 3 >, 4 >
MITC4Shell::giveLocalDirectorVectors()
{
    auto Vg = this->giveDirectorVectors();
    return {
        dot(GtoLRotationMatrix, Vg [ 0 ]),
        dot(GtoLRotationMatrix, Vg [ 1 ]),
        dot(GtoLRotationMatrix, Vg [ 2 ]),
        dot(GtoLRotationMatrix, Vg [ 3 ]),
    };
}


void
MITC4Shell::computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer)
// Returns the [6x24] displacement interpolation matrix {N} of the receiver,
// evaluated at gp.
// Zeroes in rows 4, 5, 6.
{
    auto h = interp_lin.evalN(FloatArrayF< 3 >(iLocCoord) [ { 0, 1 } ]);
    auto a = this->giveThickness();
    auto V = this->giveLocalDirectorVectors();

    FloatArrayF< 3 >e2 = { 0., 1., 0. };

    answer.resize(6, 6 * 4);
    answer.zero();
    for ( int i = 0; i < 4; ++i ) {
        auto Ve = normalize( cross(e2, V [ i ]) );
        auto VVe = cross(V [ i ], Ve);
        answer.at(1, 1 + i * 6) = answer.at(2, 2 + i * 6) = answer.at(3, 3 + i * 6) = h [ i ];
        answer.at(1, 4 + i * 6) = -iLocCoord.at(3) / 2.0 * a [ i ] * h [ i ] * VVe.at(1);
        answer.at(1, 5 + i * 6) =  iLocCoord.at(3) / 2.0 * a [ i ] * h [ i ] * Ve.at(1);
        answer.at(2, 4 + i * 6) = -iLocCoord.at(3) / 2.0 * a [ i ] * h [ i ] * VVe.at(2);
        answer.at(2, 5 + i * 6) =  iLocCoord.at(3) / 2.0 * a [ i ] * h [ i ] * Ve.at(2);
        answer.at(3, 4 + i * 6) = -iLocCoord.at(3) / 2.0 * a [ i ] * h [ i ] * VVe.at(3);
        answer.at(3, 5 + i * 6) =  iLocCoord.at(3) / 2.0 * a [ i ] * h [ i ] * Ve.at(3);
    }
}


void
MITC4Shell::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    auto scs = dynamic_cast< StructuralCrossSection * >( this->giveCrossSection() );
    //auto cs = dynamic_cast< SimpleCrossSection * >( this->giveCrossSection() );
    answer = scs->give3dDegeneratedShellStiffMtrx(rMode, gp, tStep);
}


std::array< Coordinates, 4 >
MITC4Shell::giveNodeCoordinates()
{
    std::array< Coordinates, 4 >c;
    for ( int i = 0; i < 4; ++i ) {
        c [ i ] = this->giveLocalCoordinates( this->giveNode(i + 1)->giveCoordinates() );
    }
    return c;
}

Coordinates
MITC4Shell::giveLocalCoordinates(const Coordinates &global)
{
    auto offset = global - this->giveNode(1)->giveCoordinates();
    return dot(GtoLRotationMatrix, offset);
}

void
MITC4Shell::initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    StructuralElement::initializeFrom(ir, priority);
    ParameterManager &ppm = this->giveDomain()->elementPPM;
    PM_UPDATE_PARAMETER(nPointsXY, ppm, ir, this->number, IPK_Element_nip, priority);
    PM_UPDATE_PARAMETER(nPointsZ, ppm, ir, this->number, IPK_MITC4Shell_nipZ, priority);
    PM_UPDATE_PARAMETER(directorType, ppm, ir, this->number, IPK_MITC4Shell_directorType, priority);
}


void
MITC4Shell::giveInputRecord(DynamicInputRecord &input)
{
    StructuralElement::giveInputRecord(input); // nip (numberOfGaussPoints, the in-plane points)
    input.setField(nPointsZ, IPK_MITC4Shell_nipZ.getNameCStr() );
    input.setField(directorType, IPK_MITC4Shell_directorType.getNameCStr() );
}


void
MITC4Shell::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = {
        D_u, D_v, D_w, R_u, R_v, R_w
    };
}

double
MITC4Shell::computeVolumeAround(GaussPoint *gp)
{
    FloatArrayF< 3 >lcoords = {
        gp->giveNaturalCoordinate(1),
        gp->giveNaturalCoordinate(2),
        gp->giveNaturalCoordinate(3),
    };

    auto jacobianMatrix = this->giveJacobian(lcoords);
    return det(jacobianMatrix) * gp->giveWeight();
}


MITC4Shell::ShellGeometry
MITC4Shell::giveShellGeometry()
{
    ShellGeometry geo;
    geo.c = this->giveNodeCoordinates();
    geo.a = this->giveThickness();
    geo.V = this->giveLocalDirectorVectors();
    const FloatArrayF< 3 >e2 = { 0., 1., 0. };
    for ( int k = 0; k < 4; ++k ) {
        geo.V1 [ k ] = normalize( cross(e2, geo.V [ k ]) );
        geo.V2 [ k ] = cross(geo.V [ k ], geo.V1 [ k ]);
    }
    return geo;
}


FloatMatrixF< 3, 3 >
MITC4Shell::computeJacobian(const FloatArrayF< 3 > &lcoords, const ShellGeometry &geo)
{
    // x(r1, r2, r3) = sum_k h_k (c_k + r3 a_k / 2 V_k), with the nodes out of the element plane (warped elements)
    auto h = interp_lin.evalN(lcoords [ { 0, 1 } ]);
    auto dh = interp_lin.evaldNdxi(lcoords [ { 0, 1 } ]);
    const double r3 = lcoords [ 2 ];
    FloatArrayF< 3 >g1, g2, g3;
    for ( int k = 0; k < 4; ++k ) {
        auto x = geo.c [ k ] + ( 0.5 * r3 * geo.a [ k ] ) * geo.V [ k ];
        g1 += dh(0, k) * x;
        g2 += dh(1, k) * x;
        g3 += ( 0.5 * geo.a [ k ] * h [ k ] ) * geo.V [ k ];
    }
    FloatMatrixF< 3, 3 >J;
    for ( int m = 0; m < 3; ++m ) {
        J(0, m) = g1 [ m ];
        J(1, m) = g2 [ m ];
        J(2, m) = g3 [ m ];
    }
    return J;
}


FloatMatrixF< 3, 3 >
MITC4Shell::giveJacobian(const FloatArrayF< 3 > &lcoords)
{
    return this->computeJacobian(lcoords, this->giveShellGeometry() );
}


void
MITC4Shell::computeDisplacementDerivatives(const FloatArrayF< 3 > &lcoords, const ShellGeometry &geo,
                                           FloatMatrixF< 3, 3 > &J, std::array< FloatMatrixF< 3, 24 >, 3 > &D)
{
    auto h = interp_lin.evalN(lcoords [ { 0, 1 } ]);
    auto dh = interp_lin.evaldNdxi(lcoords [ { 0, 1 } ]);
    const double r3 = lcoords [ 2 ];
    J = this->computeJacobian(lcoords, geo);

    // u = sum_k h_k (u_k + r3 a_k / 2 (-V2_k alpha_k + V1_k beta_k)); the drilling DOF does not enter
    D = {};
    for ( int k = 0; k < 4; ++k ) {
        for ( int m = 0; m < 3; ++m ) {
            D [ 0 ](m, 6 * k + m) = dh(0, k);
            D [ 1 ](m, 6 * k + m) = dh(1, k);
            const double ra = -0.5 * geo.a [ k ] * geo.V2 [ k ] [ m ];
            const double rb = 0.5 * geo.a [ k ] * geo.V1 [ k ] [ m ];
            D [ 0 ](m, 6 * k + 3) = dh(0, k) * r3 * ra;
            D [ 0 ](m, 6 * k + 4) = dh(0, k) * r3 * rb;
            D [ 1 ](m, 6 * k + 3) = dh(1, k) * r3 * ra;
            D [ 1 ](m, 6 * k + 4) = dh(1, k) * r3 * rb;
            D [ 2 ](m, 6 * k + 3) = h [ k ] * ra;
            D [ 2 ](m, 6 * k + 4) = h [ k ] * rb;
        }
    }
}


FloatArrayF< 24 >
MITC4Shell::computeCovariantStrain(const FloatMatrixF< 3, 3 > &J, const std::array< FloatMatrixF< 3, 24 >, 3 > &D, int p)
{
    // e_ij = (g_i . u_,j + g_j . u_,i) / 2, g_i the rows of J
    const int i = covariantPairs [ p ] [ 0 ], j = covariantPairs [ p ] [ 1 ];
    FloatArrayF< 24 >e;
    for ( int n = 0; n < 24; ++n ) {
        double v = 0.;
        for ( int m = 0; m < 3; ++m ) {
            v += J(i, m) * D [ j ](m, n) + J(j, m) * D [ i ](m, n);
        }
        e [ n ] = 0.5 * v;
    }
    return e;
}


FloatArrayF< 24 >
MITC4Shell::computeCovariantStrain(const FloatArrayF< 3 > &lcoords, const ShellGeometry &geo, int p)
{
    FloatMatrixF< 3, 3 >J;
    std::array< FloatMatrixF< 3, 24 >, 3 >D;
    this->computeDisplacementDerivatives(lcoords, geo, J, D);
    return this->computeCovariantStrain(J, D, p);
}


void
MITC4Shell::computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    // This element adds an additional stiffness for the so called drilling dofs.
    StructuralElement::computeStiffnessMatrix(answer, rMode, tStep);

    bool drillType = this->giveStructuralCrossSection()->give(CS_DrillingType, this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0) );
    IntArray drillDofs = { 6, 12, 18, 24 };
    if ( drillType == 1 ) {
        FloatMatrix drillStiffness;
        this->computeDrillingSpringStiffness(drillStiffness, tStep);
        answer.assemble(drillStiffness, drillDofs);
    } else {
        // the absolute penalty of drillstiffness (without it the drilling rotations have no stiffness)
        FloatMatrix drillStiffness;
        this->computeAbsoluteDrillingStiffness(drillStiffness);
        if ( drillStiffness.isNotEmpty() ) {
            answer.assemble(drillStiffness, drillDofs);
        }
    }
}


void
MITC4Shell::computeAbsoluteDrillingStiffness(FloatMatrix &answer)
{
    answer.clear();
    GaussPoint *gp0 = this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);
    const double k = this->giveStructuralCrossSection()->give(CS_DrillingStiffness, gp0);
    if ( k <= 0. ) {
        return;
    }
    // the mid-surface with the 2x2 Gauss rule (weights 1), exact for the products of the bilinear functions on a
    // parallelogram, and the area in the element plane; fixed-size types, no heap temporaries per point
    const double g = 1. / std::sqrt(3.);
    const FloatArrayF< 4 >quarter = { 0.25, 0.25, 0.25, 0.25 };
    FloatMatrixF< 4, 4 >K;
    for ( double xi : { -g, g } ) {
        for ( double eta : { -g, g } ) {
            auto dn = interp_lin.evalN({ xi, eta }) - quarter;
            K += dyad(dn, dn) * ( k * this->computeMidSurfaceJacobian({ xi, eta }) );
        }
    }
    answer = K;
}

void
MITC4Shell::giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord)
{
    // This element adds an additional stiffness for the so called drilling dofs.
    StructuralElement::giveInternalForcesVector(answer, tStep, useUpdatedGpRecord);

    bool drillType = this->giveStructuralCrossSection()->give(CS_DrillingType, this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0) );
    FloatMatrix drillStiffness;
    if ( drillType == 1 ) {
        this->computeDrillingSpringStiffness(drillStiffness, tStep);
    } else {
        this->computeAbsoluteDrillingStiffness(drillStiffness);
    }

    if ( drillStiffness.isNotEmpty() ) {
        FloatArray tmp, drillUnknowns, drillMoment;
        IntArray drillDofs = {
            6, 12, 18, 24
        };
        this->computeVectorOf(VM_Total, tStep, tmp);
        drillUnknowns.beSubArrayOf(tmp, drillDofs);
        drillMoment.beProductOf(drillStiffness, drillUnknowns);
        answer.assemble(drillMoment, drillDofs);
    }
}


double
MITC4Shell::giveDrillCoeff(TimeStep *tStep)
{
    // reldrillstiffness (default 0.001) times the smallest nonzero diagonal term of the elastic stiffness (without the
    // spring), computed once: the spring is then the same in every step and iteration (it followed the tangent of the
    // last stiffness), also for the internal forces before the first stiffness (they used zero), and after a restart
    // (stored in the context); an element without elastic stiffness (all zero) gets no spring, until it has one
    if ( drillCoeff <= 0. ) {
        GaussPoint *gp0 = this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);
        double relDrillCoeff = this->giveStructuralCrossSection()->give(CS_RelDrillingStiffness, gp0);
        if ( relDrillCoeff == 0.0 ) {
            relDrillCoeff = 0.001; // default
        }
        FloatMatrix K;
        StructuralElement::computeStiffnessMatrix(K, ElasticStiffness, tStep);
        double kmin = 0.;
        for ( int i = 1; i <= K.giveNumberOfRows(); i++ ) {
            if ( K.at(i, i) != 0. && ( kmin == 0. || K.at(i, i) < kmin ) ) {
                kmin = K.at(i, i);
            }
        }
        drillCoeff = relDrillCoeff * kmin;
    }
    return drillCoeff;
}


void
MITC4Shell::computeDrillingSpringStiffness(FloatMatrix &answer, TimeStep *tStep)
{
    const double c = this->giveDrillCoeff(tStep);
    // drillCoeff on the deviations of the drilling rotations from their mean over the element, drillMeanFactor times
    // it on the mean: (drillCoeff / 2) (sum_k (gamma_k - mean)^2 + drillMeanFactor 4 mean^2). On a curved mesh with directortype 0 (the
    // directors are the normals of the elements, which differ at a node) the bending of the elements needs the
    // rotation of the shell about its normal, which a spring on the drilling rotations themselves resisted: it
    // stiffened the shell (NAFEMS LE3 hemisphere, 3 x 32 x 32 elements: u_x at A -40 %, now -0.5 %). The small part on
    // the mean keeps the drilling rotations supported on a flat mesh, where the uniform drilling rotation of all the
    // elements would otherwise be free.
    answer.resize(4, 4);
    for ( int i = 1; i <= 4; ++i ) {
        for ( int j = 1; j <= 4; ++j ) {
            answer.at(i, j) = c * ( ( i == j ? 1. : 0. ) - 0.25 * ( 1. - drillMeanFactor ) );
        }
    }
}

void
MITC4Shell::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int li, int ui)
// Returns the [6x24] strain-displacement matrix {B} of the receiver, evaluated at gp: the strains in the local axes
// of the element, xx, yy, zz (zero), yz, xz, xy, engineering shear.
{
    const double r1 = gp->giveNaturalCoordinate(1);
    const double r2 = gp->giveNaturalCoordinate(2);
    const double r3 = gp->giveNaturalCoordinate(3);
    auto geo = this->giveShellGeometry();

    // the covariant strains e_11, e_22, e_33, e_12 of the degenerated shell (rows 0, 1, 2, 5 of e), from the geometry
    // of the nodes and directors (also out of the element plane, so that rigid motions of a warped element are strain
    // free)
    FloatMatrixF< 3, 3 >J;
    std::array< FloatMatrixF< 3, 24 >, 3 >D;
    this->computeDisplacementDerivatives({ r1, r2, r3 }, geo, J, D);
    FloatMatrixF< 6, 24 >e;
    for ( int p : { 0, 1, 2, 5 } ) {
        e.setRow(this->computeCovariantStrain(J, D, p), p);
    }

    // MITC4 (Dvorkin and Bathe 1984): the transverse shear strains e_13 (row 4) of the edge midpoints A (0, 1) and
    // C (0, -1), and e_23 (row 3) of D (1, 0) and B (-1, 0), interpolated linearly across the element
    auto eA = this->computeCovariantStrain({ 0., 1., r3 }, geo, 4);
    auto eC = this->computeCovariantStrain({ 0., -1., r3 }, geo, 4);
    auto eD = this->computeCovariantStrain({ 1., 0., r3 }, geo, 3);
    auto eB = this->computeCovariantStrain({ -1., 0., r3 }, geo, 3);
    e.setRow(0.5 * ( 1. + r2 ) * eA + 0.5 * ( 1. - r2 ) * eC, 4);
    e.setRow(0.5 * ( 1. + r1 ) * eD + 0.5 * ( 1. - r1 ) * eB, 3);

    // to the local Cartesian axes: eps_kl = e_ij (dr_i/dx_k) (dr_j/dx_l), G = inv(J), G(k, i) = dr_i/dx_k; the
    // normal strain zz is left zero (the degenerated shell material has sigma_zz = 0)
    auto G = inv(J);
    answer.resize(6, 24);
    answer.zero();
    for ( int q : { 0, 1, 3, 4, 5 } ) {
        const int k = covariantPairs [ q ] [ 0 ], l = covariantPairs [ q ] [ 1 ];
        const double engineering = ( k == l ) ? 1. : 2.;
        for ( int p = 0; p < 6; ++p ) {
            const int i = covariantPairs [ p ] [ 0 ], j = covariantPairs [ p ] [ 1 ];
            double c = ( i == j ) ? G(k, i) * G(l, i) : G(k, i) * G(l, j) + G(k, j) * G(l, i);
            c *= engineering;
            if ( c != 0. ) {
                for ( int n = 0; n < 24; ++n ) {
                    answer(q, n) += c * e(p, n);
                }
            }
        }
    }
}


std::array< double, 4 >
MITC4Shell::giveThickness()
{
    // asked at the natural coordinates of the nodes on the mid-surface (local): a cross section that needs global
    // coordinates gets them from computeGlobalCoordinates, which without r3 needs no thickness (the nodal coordinates
    // exactly); with global coordinates, one that needs local ones would ask computeLocalCoordinates, which needs the
    // thickness (recursion)
    return {
        this->giveCrossSection()->give(CS_Thickness, giveNodeNaturalCoordinates(0), this, true),
        this->giveCrossSection()->give(CS_Thickness, giveNodeNaturalCoordinates(1), this, true),
        this->giveCrossSection()->give(CS_Thickness, giveNodeNaturalCoordinates(2), this, true),
        this->giveCrossSection()->give(CS_Thickness, giveNodeNaturalCoordinates(3), this, true),
    };
}


void
MITC4Shell::postInitialize()
{
    StructuralElement::postInitialize();

    auto e = this->computeLocalBaseVectors();

    for ( int i = 1; i <= 3; i++ ) {
        GtoLRotationMatrix.at(1, i) = e [ 0 ].at(i);
        GtoLRotationMatrix.at(2, i) = e [ 1 ].at(i);
        GtoLRotationMatrix.at(3, i) = e [ 2 ].at(i);
    }
}

std::array< FloatArrayF< 3 >, 3 >
MITC4Shell::computeLocalBaseVectors()
{
    // compute A - (node2+node3)/2
    auto coordA = 0.5 * ( FloatArrayF< 3 >( this->giveNode(2)->giveCoordinates() ) + FloatArrayF< 3 >( this->giveNode(3)->giveCoordinates() ) );
    // compute B - (node1+node4)/2
    auto coordB = 0.5 * ( FloatArrayF< 3 >( this->giveNode(1)->giveCoordinates() ) + FloatArrayF< 3 >( this->giveNode(4)->giveCoordinates() ) );
    // compute e1' = [B-A]
    auto e1 = normalize(coordB - coordA);

    // compute A - (node3+node4)/2
    auto coordC = 0.5 * ( FloatArrayF< 3 >( this->giveNode(4)->giveCoordinates() ) + FloatArrayF< 3 >( this->giveNode(3)->giveCoordinates() ) );
    // compute B - (node2+node1)/2
    auto coordD = 0.5 * ( FloatArrayF< 3 >( this->giveNode(1)->giveCoordinates() ) + FloatArrayF< 3 >( this->giveNode(2)->giveCoordinates() ) );

    // compute help = [D-C]
    auto help = coordD - coordC;
    // compute e3' : vector product of e1' x help
    auto e3 = normalize( cross(e1, help) );
    // now from e3' x e1' compute e2'
    auto e2 = cross(e3, e1);
    return { e1, e2, e3 };
}

std::array< FloatMatrixF< 3, 3 >, 4 >
MITC4Shell::computeLToDirectorRotationMatrix()
// Returns the rotation matrix of the reciever of the size [3,3]
// {alpha_i,beta_i} = Ti * {rotL_xi, rotL_yi, rotL_zi}
//      alpha_i, beta_i - rotations about the components of director vector at node i
//      r1_i, r2_i, r3_i, - rotations about local coordinates e1', e2', e3'
//
// local coordinate (described by vector triplet e1',e2',e3') is defined as follows:
//
// e1'    : [N4-N3]    Ni - means i - th node
// help   : [N2-N3]
// e3'    : e1' x help
// e2'    : e3' x e1'
{
    //auto [e1, e2, e3, e4] = this->computeLocalBaseVectors();
    auto e = this->computeLocalBaseVectors();
    auto V = this->giveDirectorVectors();

    std::array< FloatMatrixF< 3, 3 >, 4 >answer;
    for ( int i = 0; i < 4; ++i ) {
        auto Ve = normalize( cross(e [ 1 ], V [ i ]) );
        auto VV = cross(V [ i ], Ve);

        answer [ i ].at(1, 1) = dot(Ve, e [ 0 ]);
        answer [ i ].at(1, 2) = dot(Ve, e [ 1 ]);
        answer [ i ].at(1, 3) = dot(Ve, e [ 2 ]);

        answer [ i ].at(2, 1) = dot(VV, e [ 0 ]);
        answer [ i ].at(2, 2) = dot(VV, e [ 1 ]);
        answer [ i ].at(2, 3) = dot(VV, e [ 2 ]);

        answer [ i ].at(3, 1) = dot(V [ i ], e [ 0 ]);
        answer [ i ].at(3, 2) = dot(V [ i ], e [ 1 ]);
        answer [ i ].at(3, 3) = dot(V [ i ], e [ 2 ]);
    }
    return answer;
}


bool
MITC4Shell::computeGtoLRotationMatrix(FloatMatrix &answer)
// Returns the rotation matrix of the receiver of the size [24,24]
// r(local) = T * r(global)
// for one node (r written transposed): {u,v,w,alpha,beta} = T * {u,v,w,r1,r2,r3}
{
    auto LtoDir = this->computeLToDirectorRotationMatrix();

    answer.resize(24, 24);
    answer.zero();

    for ( int i = 0; i <= 3; i++ ) {
        answer.setSubMatrix(GtoLRotationMatrix, i * 6 + 1, i * 6 + 1);
        auto help = dot(LtoDir [ i ], GtoLRotationMatrix);
        answer.setSubMatrix(help, i * 6 + 4, i * 6 + 4);
    }

    return 1;
}


void
MITC4Shell::computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveRealStress_3dDegeneratedShell(strain, gp, tStep);
}


FloatArrayF< 6 >
MITC4Shell::giveLocalStress(GaussPoint *gp, TimeStep *tStep)
{
    // the stress of the material status (the last converged state), as the other elements report it: output must not
    // evaluate the material (that writes the temporary state, and a time-dependent material would take another time
    // increment); the cross section rotates the stress of a rotated layer to the element axes
    FloatArray stress;
    if ( !this->giveStructuralCrossSection()->giveIPValue(stress, gp, IST_StressTensor, tStep) || stress.giveSize() != 6 ) {
        OOFEM_ERROR("element %d: no stress at integration point %d", this->giveLabel(), gp->giveNumber() );
    }
    return stress;
}


FloatMatrix
MITC4Shell::giveCharacteristicTensor(CharTensor type, GaussPoint *gp, TimeStep *tStep)
{
    auto mat = dynamic_cast< StructuralMaterial * >( this->giveStructuralCrossSection()->giveMaterial(gp) );

    if ( type == GlobalForceTensor ) {
        auto stress = mat->transformStressVectorTo(GtoLRotationMatrix, this->giveLocalStress(gp, tStep), false);
        return from_voigt_stress_6(stress);
    } else if ( type == GlobalStrainTensor ) {
        FloatArray localStrain;
        this->computeStrainVector(localStrain, gp, tStep);
        auto strain = mat->transformStrainVectorTo(GtoLRotationMatrix, localStrain, false);
        return from_voigt_strain_6(strain);
    } else {
        throw std::runtime_error("unsupported tensor mode");
    }
}

void
MITC4Shell::printOutputAt(FILE *file, TimeStep *tStep)
{
    FloatArray v;
    fprintf(file, "element %d (%8d):\n", this->giveLabel(), number);

    for ( int i = 0; i < nPointsXY; i++ ) {
        auto points = this->giveThroughThicknessPoints(i);
        if ( points.empty() ) {
            break; // nip gives fewer in-plane points than it says (not a square number)
        }
        fprintf(file, "  GP %d :", i + 1);

        fprintf(file, "  forces     ");
        for ( auto &val : this->giveMidplaneIPValue(i, IST_ShellForceTensor, tStep) ) {
            fprintf(file, " %.4e", val);
        }

        fprintf(file, "\n          moments    ");
        for ( auto &val : this->giveMidplaneIPValue(i, IST_ShellMomentTensor, tStep) ) {
            fprintf(file, " %.4e", val);
        }

        fprintf(file, "\n          strains    ");
        for ( auto &val : this->giveMidplaneIPValue(i, IST_ShellStrainTensor, tStep) ) {
            fprintf(file, " %.4e", val);
        }

        fprintf(file, "\n          curvatures ");
        for ( auto &val : this->giveMidplaneIPValue(i, IST_CurvatureTensor, tStep) ) {
            fprintf(file, " %.4e", val);
        }

        for ( int j = 0; j < ( int ) points.size(); j++ ) {
            auto gp = points [ j ];

            fprintf(file, "\n          GP %d.%d :", i + 1, j + 1);

            this->giveIPValue(v, gp, IST_StrainTensor, tStep);
            fprintf(file, "    strains    ");
            for ( auto &val : v ) {
                fprintf(file, " %.4e", val);
            }

            this->giveIPValue(v, gp, IST_StressTensor, tStep);
            fprintf(file, "\n                      stresses   ");
            for ( auto &val : v ) {
                fprintf(file, " %.4e", val);
            }
        }
        fprintf(file, "\n");
    }
}

namespace {
/// The in-plane natural coordinates (r1, r2) of an integration point.
std::pair< double, double >inPlaneCoordinates(GaussPoint *gp)
{
    return { gp->giveNaturalCoordinate(1), gp->giveNaturalCoordinate(2) };
}
}


std::vector< std::pair< double, double > >
MITC4Shell::giveInPlaneCoordinates()
{
    // the points through the thickness of an in-plane point are consecutive in one layer, but a layered cross section
    // repeats all in-plane points for each layer, with its own number of points through the layer; the in-plane
    // coordinates of a point are computed in the same way in every layer, so they compare exactly
    std::vector< std::pair< double, double > >answer;
    for ( auto &gp : *integrationRulesArray [ 0 ] ) {
        auto c = inPlaneCoordinates(gp);
        if ( std::find(answer.begin(), answer.end(), c) == answer.end() ) {
            answer.push_back(c);
        }
    }
    return answer;
}


std::vector< GaussPoint * >
MITC4Shell::giveThroughThicknessPoints(int gpXY)
{
    std::vector< GaussPoint * >answer;
    auto inPlane = this->giveInPlaneCoordinates();
    if ( gpXY >= 0 && gpXY < ( int ) inPlane.size() ) {
        for ( auto &gp : *integrationRulesArray [ 0 ] ) {
            if ( inPlaneCoordinates(gp) == inPlane [ gpXY ] ) {
                answer.push_back(gp);
            }
        }
    }
    return answer;
}


int
MITC4Shell::giveInPlanePointNumber(GaussPoint *gp)
{
    auto inPlane = this->giveInPlaneCoordinates();
    auto it = std::find(inPlane.begin(), inPlane.end(), inPlaneCoordinates(gp) );
    if ( it == inPlane.end() ) {
        OOFEM_ERROR("element %d: integration point %d is not below an in-plane point of the element", this->giveLabel(), gp->giveNumber() );
    }
    return it - inPlane.begin();
}


FloatArray
MITC4Shell::giveMidplaneIPValue(int gpXY, InternalStateType type, TimeStep *tStep)
{
    auto points = this->giveThroughThicknessPoints(gpXY);
    if ( points.empty() ) {
        OOFEM_ERROR("element %d: no in-plane integration point %d", this->giveLabel(), gpXY + 1);
    }
    if ( type == IST_ShellMomentTensor || type == IST_ShellForceTensor ) {
        FloatArrayF< 6 >mLocal;

        // the thickness normal to the element, sum h_k a_k V_z,k: the geometry x = sum h_k (X_k + r3 a_k / 2 V_k) puts
        // the point r3 at the local z = r3 / 2 sum h_k a_k V_z,k (as in det J of computeVolumeAround and in the
        // curvatures below), at the mid-surface point shared by the points through the thickness
        auto geo = this->giveShellGeometry();
        auto h = interp_lin.evalN({ points [ 0 ]->giveNaturalCoordinate(1), points [ 0 ]->giveNaturalCoordinate(2) });
        double thickness = 0.;
        for ( int k = 0; k < 4; k++ ) {
            thickness += h [ k ] * geo.a [ k ] * geo.V [ k ] [ 2 ];
        }
        // a director against the local z (inconsistent directors) would flip the signs of the resultants
        if ( thickness <= 1.e-12 * geo.a [ 0 ] ) {
            OOFEM_ERROR("element %d: the directors are in the plane of the element or point against its normal", this->giveLabel() );
        }
        // the weights of the rule are products of the in-plane and the through-thickness weights; the latter sum to 2
        // (the length of r3 in [-1, 1], also over the layers), which gives the in-plane weight
        double inPlaneWeight = 0.;
        for ( auto gp : points ) {
            inPlaneWeight += gp->giveWeight();
        }
        inPlaneWeight /= 2.;
        for ( auto gp : points ) {
            double J = thickness / 2.0;
            double z;
            if (  type == IST_ShellMomentTensor ) {
                z = gp->giveNaturalCoordinates().at(3) * ( thickness / 2 );
            } else { /*if (  type == IST_ShellForceTensor )*/
                z = 1;
            }
            double w = gp->giveWeight() / inPlaneWeight * J * z;

            mLocal += w * this->giveLocalStress(gp, tStep);
        }

        // local to global
        return StructuralMaterial::transformStressVectorTo(GtoLRotationMatrix, mLocal, false);
    } else if ( type == IST_CurvatureTensor ) {
        // the curvatures kappa_x, kappa_y, kappa_xy (engineering) in the local axes: the difference of the in-plane
        // strains of the top (r3 = 1) and bottom (r3 = -1) surfaces divided by their distance along the local z (the
        // thickness is measured along the director), at the point of the mid-surface below the integration point; on a
        // flat element the strains vary linearly through the thickness and this is d(eps)/dz, for any directors (the
        // rotations are about the axes V1, V2 of the directors, not the local x, y)
        const auto &coords = points [ 0 ]->giveNaturalCoordinates();
        GaussIntegrationRule iRule(1, this, 1, 10);
        FloatArray dofs, epsTop, epsBottom;
        FloatMatrix B;
        this->computeVectorOf(VM_Total, tStep, dofs);
        GaussPoint top(& iRule, 1, Vec3(coords.at(1), coords.at(2), 1.), 1., this->giveMaterialMode() );
        GaussPoint bottom(& iRule, 2, Vec3(coords.at(1), coords.at(2), -1.), 1., this->giveMaterialMode() );
        this->computeBmatrixAt(& top, B);
        epsTop.beProductOf(B, dofs);
        this->computeBmatrixAt(& bottom, B);
        epsBottom.beProductOf(B, dofs);

        auto h = interp_lin.evalN({ coords.at(1), coords.at(2) });
        auto geo = this->giveShellGeometry();
        double dz = 0.; // the local z of the top surface minus that of the bottom one
        for ( int k = 0; k < 4; k++ ) {
            dz += h [ k ] * geo.a [ k ] * geo.V [ k ] [ 2 ];
        }
        if ( std::fabs(dz) <= 1.e-12 * geo.a [ 0 ] ) {
            OOFEM_ERROR("element %d: the directors are in the plane of the element", this->giveNumber() );
        }
        FloatArrayF< 6 >cLocal;
        for ( int i : { 1, 2, 6 } ) {
            cLocal.at(i) = ( epsTop.at(i) - epsBottom.at(i) ) / dz;
        }

        return StructuralMaterial::transformStrainVectorTo(GtoLRotationMatrix, cLocal, false);
    } else if ( type == IST_ShellStrainTensor ) {
        auto coords = points [ 0 ]->giveNaturalCoordinates();
        coords.at(3) = 0.; //set to midplane
        GaussIntegrationRule iRule(1, this, 1, 10);
        GaussPoint midGP(& iRule, 1, coords, 1, this->giveMaterialMode() );

        FloatArray answer;
        this->giveIPValue(answer, & midGP, IST_StrainTensor, tStep);
        return answer;
    } else {
        throw std::runtime_error("unknown type");
    }
}

void
MITC4Shell::setupIRForMassMtrxIntegration(IntegrationRule &iRule)
{
    this->giveCrossSection()->setupIntegrationPoints(iRule, nPointsXY, nPointsZ, this);
}

int
MITC4Shell::giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep)
{
    if ( type == IST_StrainTensor ) {
        auto globTensor = this->giveCharacteristicTensor(GlobalStrainTensor, gp, tStep);
        answer = to_voigt_strain_33(globTensor);
        return 1;
    } else if ( type == IST_StressTensor ) {
        auto globTensor = this->giveCharacteristicTensor(GlobalForceTensor, gp, tStep);
        answer = to_voigt_stress_33(globTensor);
        return 1;
    } else if ( type == IST_ShellMomentTensor || type == IST_ShellForceTensor || type == IST_CurvatureTensor || type == IST_ShellStrainTensor ) {
        answer = this->giveMidplaneIPValue(this->giveInPlanePointNumber(gp), type, tStep);

        return 1;
    } else {
        return StructuralElement::giveIPValue(answer, gp, type, tStep);
    }
}


bool
MITC4Shell::computeLocalCoordinates(FloatArray &answer, const Coordinates &coords)
// The natural coordinates (r1, r2, r3) of a point: r1, r2 of its projection along the local z axis of the element onto
// the mid-surface, r3 = 2 d / a with d its distance from the mid-surface along z and a the thickness there (both from
// the nodes, also out of the element plane when the element is warped). True when the point lies in the element and
// within the thickness. Exact for the directors along the local z axis (directortype 0); with tilted directors the
// projection starts Newton iterations that invert computeGlobalCoordinates, and a point for which they do not
// converge is reported as outside.
{
    auto x = this->giveLocalCoordinates(coords);
    auto c = this->giveNodeCoordinates();
    std::vector< Coordinates >lc(c.begin(), c.end() );
    FloatArray llc;
    bool inplane = interp_lin.global2local(llc, x, FEIVertexListGeometryWrapper(lc, interp_lin.giveGeometryType() ) ) > 0;

    auto h = interp_lin.evalN({ llc [ 0 ], llc [ 1 ] });
    auto a = this->giveThickness();
    double zmid = 0., thick = 0.;
    for ( int k = 0; k < 4; k++ ) {
        zmid += h [ k ] * c [ k ] [ 2 ];
        thick += h [ k ] * a [ k ];
    }
    if ( thick <= 0. ) {
        OOFEM_ERROR("element %d: no positive thickness of the cross section", this->giveNumber() );
    }
    double r3 = 2. * ( x [ 2 ] - zmid ) / thick;
    answer = Vec3(llc [ 0 ], llc [ 1 ], r3);

    if ( directorType != 0 ) {
        // tilted directors: the projection along z is only a start; Newton iterations on the geometry of the element,
        // x(r) = sum_k h_k(r1, r2) (X_k + r3 a_k / 2 V_k) = coords (the inverse of computeGlobalCoordinates)
        auto V = this->giveDirectorVectors();
        std::array< FloatArrayF< 3 >, 4 >X;
        double size = 0., xmax = 0.;
        for ( int k = 0; k < 4; k++ ) {
            X [ k ] = FloatArrayF< 3 >( this->giveNode(k + 1)->giveCoordinates() );
            xmax = std::max(xmax, norm(X [ k ]) );
        }
        for ( int k = 0; k < 4; k++ ) {
            size = std::max(size, norm(X [ k ] - X [ ( k + 2 ) % 4 ]) );
        }
        // the residual cannot get below the rounding of the coordinates (far from the origin, small elements)
        const double tol = 1.e-13 * size + 8. * std::numeric_limits< double >::epsilon() * xmax;
        const FloatArrayF< 3 >target(coords);
        FloatArrayF< 3 >r = { llc [ 0 ], llc [ 1 ], r3 };
        bool converged = false;
        for ( int iter = 0; iter < 20; iter++ ) {
            auto hk = interp_lin.evalN({ r [ 0 ], r [ 1 ] });
            auto dh = interp_lin.evaldNdxi({ r [ 0 ], r [ 1 ] });
            FloatArrayF< 3 >res = -target;
            FloatMatrixF< 3, 3 >J;
            for ( int k = 0; k < 4; k++ ) {
                auto p = X [ k ] + ( 0.5 * r [ 2 ] * a [ k ] ) * V [ k ];
                res += hk [ k ] * p;
                for ( int i = 0; i < 3; i++ ) {
                    J(i, 0) += dh(0, k) * p [ i ];
                    J(i, 1) += dh(1, k) * p [ i ];
                    J(i, 2) += 0.5 * hk [ k ] * a [ k ] * V [ k ] [ i ];
                }
            }
            if ( norm(res) <= tol ) {
                converged = true;
                break;
            }
            // no exception (the callers may run in parallel regions): a singular Jacobian ends the iterations
            auto [ ok, dr ] = solve_check(J, res);
            if ( !ok ) {
                break;
            }
            r -= dr;
        }
        answer = Vec3(r [ 0 ], r [ 1 ], r [ 2 ]);
        if ( !converged || !std::isfinite(r [ 0 ] + r [ 1 ] + r [ 2 ]) ) {
            // far from the element (the geometry x(r) folds over for large |r3| of a curved element)
            return false;
        }
        inplane = std::fabs(r [ 0 ]) <= 1. + 1.e-6 && std::fabs(r [ 1 ]) <= 1. + 1.e-6;
        r3 = r [ 2 ];
    }

    return inplane && std::fabs(r3) <= 1. + 1.e-6; // the tolerance of FEI2dQuadLin::global2local
}



int
MITC4Shell::computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords)
{
    // x = sum_k h_k (X_k + r3 a_k / 2 V_k), the geometry of the element (the mid-surface when lcoords has no r3); the
    // inverse of computeLocalCoordinates
    auto h = interp_lin.evalN({ lcoords.at(1), lcoords.at(2) });
    const double r3 = lcoords.giveSize() > 2 ? lcoords.at(3) : 0.;
    answer = Coordinates { 0., 0., 0. };
    for ( int k = 0; k < 4; k++ ) {
        answer += h [ k ] * FloatArrayF< 3 >( this->giveNode(k + 1)->giveCoordinates() );
    }
    if ( r3 != 0. ) { // the directors and thicknesses only off the mid-surface (directortype 1 searches the neighbours)
        auto V = this->giveDirectorVectors();
        auto a = this->giveThickness();
        for ( int k = 0; k < 4; k++ ) {
            answer += ( 0.5 * r3 * a [ k ] * h [ k ] ) * V [ k ];
        }
    }
    return true;
}


int
MITC4Shell::computeLoadGToLRotationMtrx(FloatMatrix &answer)
// Returns the rotation matrix of the receiver of the size [5,6]
// f(local) = T * f(global)
{
    answer.resize(6, 6);
    answer.zero();

    for ( int i = 1; i <= 3; i++ ) {
        answer.at(1, i) = answer.at(4, i + 3) = GtoLRotationMatrix.at(1, i);
        answer.at(2, i) = answer.at(5, i + 3) = GtoLRotationMatrix.at(2, i);
        answer.at(3, i) = answer.at(6, i + 3) = GtoLRotationMatrix.at(3, i);
    }

    return 1;
}


void
MITC4Shell::NodalAveragingRecoveryMI_computeNodalValue(FloatArray &answer, int node,
                                                       InternalStateType type, TimeStep *tStep, IPValueFrame frame)
{
    FloatMatrixF< 3, 3 >A;
    std::vector< FloatArrayF< 3 > >r;
    FloatArray val;
    int size = 0;
    for ( GaussPoint *gp : * integrationRulesArray [ 0 ] ) {
        giveIPValueInFrame(val, gp, type, tStep, frame);
        if ( size == 0 ) {
            size = val.giveSize();
            r.resize(size);
        }

        const auto &coord = gp->giveNaturalCoordinates();
        double u = coord.at(1);
        double v = coord.at(2);

        A.at(1, 1) += 1;
        A.at(1, 2) += u;
        A.at(1, 3) += v;
        A.at(2, 1) += u;
        A.at(2, 2) += u * u;
        A.at(2, 3) += u * v;
        A.at(3, 1) += v;
        A.at(3, 2) += v * u;
        A.at(3, 3) += v * v;

        for ( int j = 0; j < size; j++ ) {
            double y = val [ j ];
            r [ j ].at(1) += y;
            r [ j ].at(2) += y * u;
            r [ j ].at(3) += y * v;
        }
    }

    // the least-squares plane a + b r1 + c r2 through the values; one in-plane point (nip 1) gives only the constant
    std::vector< FloatArrayF< 3 > >b(size);
    if ( this->giveInPlaneCoordinates().size() < 3 ) {
        for ( int i = 0; i < size; ++i ) {
            b [ i ].at(1) = r [ i ].at(1) / A.at(1, 1);
        }
    } else {
        auto invA = inv(A);
        for ( int i = 0; i < size; ++i ) {
            b [ i ] = dot(invA, r [ i ]);
        }
    }

    double x1 = 0.0, x2 = 0.0;
    switch ( node ) {
    case 1:
        x1 =  1.0;
        x2 =  1.0;
        break;
    case 2:
        x1 = -1.0;
        x2 =  1.0;
        break;
    case 3:
        x1 = -1.0;
        x2 = -1.0;
        break;
    case 4:
        x1 =  1.0;
        x2 = -1.0;
        break;
    default:
        OOFEM_ERROR("unsupported node");
    }

    answer.resize(size);
    for ( int j = 0; j < size; j++ ) {
        answer [ j ] = b [ j ].at(1) + x1 * b [ j ].at(2) + x2 * b [ j ].at(3);
    }
}


void
MITC4Shell::giveEdgeDofMapping(IntArray &answer, int iEdge) const
{
    if ( iEdge == 1 ) { // edge between nodes 1 2
        answer = {
            1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12
        };
    } else if ( iEdge == 2 ) { // edge between nodes 2 3
        answer = {
            7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18
        };
    } else if ( iEdge == 3 ) { // edge between nodes 3 4
        answer = {
            13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24
        };
    } else if ( iEdge == 4 ) { // edge between nodes 4 1
        answer = {
            19, 20, 21, 22, 23, 24, 1, 2, 3, 4, 5, 6
        };
    } else {
        OOFEM_ERROR("wrong edge number");
    }
}


double
MITC4Shell::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    // the edge is straight: half of its length in space (also when the element is warped, its nodes out of the element
    // plane), per unit of the parent coordinate
    const auto &edgeNodes = this->interp_lin.computeLocalEdgeMapping(iEdge);
    auto n1 = FloatArrayF< 3 >( this->giveNode(edgeNodes.at(1) )->giveCoordinates() );
    auto n2 = FloatArrayF< 3 >( this->giveNode(edgeNodes.at(2) )->giveCoordinates() );
    return 0.5 * norm(n2 - n1) * gp->giveWeight();
}

#if 0
void
MITC4Shell::computeEdgeIpGlobalCoords(FloatArray &answer, GaussPoint *gp, int iEdge)
{
    auto lc = this->giveNodeCoordinates();

    FloatArray local;
    this->interp_lin.edgeLocal2global(local, iEdge, gp->giveNaturalCoordinates(), FEIVertexListGeometryWrapper(lc) );
    local.resize(3);
    local.at(3) = 0.;

    answer = local; // MITC4 - todo
    // answer.beProductOf(this->lcsMatrix, local);
}
#endif

int
MITC4Shell::computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp)
{
    auto e = this->computeLocalBaseVectors();

    const auto &edgeNodes = this->interp_lin.computeLocalEdgeMapping(iEdge);

    auto n1 = FloatArrayF< 3 >( this->giveNode(edgeNodes.at(1) )->giveCoordinates() );
    auto n2 = FloatArrayF< 3 >( this->giveNode(edgeNodes.at(2) )->giveCoordinates() );

    // the axes of the edge: x along the edge (from its second node to its first one), y normal to the edge and to e3
    // (in the element plane), z = x y (the part of e3 normal to the edge); orthonormal also when the edge of a warped
    // element is not in the element plane
    auto xl = normalize(n1 - n2);
    auto yl = normalize( cross(e [ 2 ], xl) );
    auto zl = cross(xl, yl);

    answer.resize(6, 6);
    answer.zero();

    answer.at(1, 1) = answer.at(4, 4) = dot(e [ 0 ], xl);
    answer.at(1, 2) = answer.at(4, 5) = dot(e [ 0 ], yl);
    answer.at(1, 3) = answer.at(4, 6) = dot(e [ 0 ], zl);
    answer.at(2, 1) = answer.at(5, 4) = dot(e [ 1 ], xl);
    answer.at(2, 2) = answer.at(5, 5) = dot(e [ 1 ], yl);
    answer.at(2, 3) = answer.at(5, 6) = dot(e [ 1 ], zl);
    answer.at(3, 1) = answer.at(6, 4) = dot(e [ 2 ], xl);
    answer.at(3, 2) = answer.at(6, 5) = dot(e [ 2 ], yl);
    answer.at(3, 3) = answer.at(6, 6) = dot(e [ 2 ], zl);

    return 1;
}



void
MITC4Shell::computeSurfaceNMatrixAt(FloatMatrix &answer, int iSurf, GaussPoint *sgp)
{
    const auto &coords2 = sgp->giveNaturalCoordinates();
    FloatArray coords = Vec3( coords2 [ 0 ], coords2 [ 1 ], 0. );
    this->computeNmatrixAt(coords, answer);
}

void
MITC4Shell::giveSurfaceDofMapping(IntArray &answer, int iSurf) const
{
    if ( iSurf == 1 ) {
        answer.enumerate(24);
    } else {
        OOFEM_ERROR("wrong surface number");
    }
}

double
MITC4Shell::computeSurfaceVolumeAround(GaussPoint *gp, int iSurf)
{
    return this->computeMidSurfaceJacobian({ gp->giveNaturalCoordinate(1), gp->giveNaturalCoordinate(2) }) * gp->giveWeight();
}


double
MITC4Shell::computeMidSurfaceJacobian(const FloatArrayF< 2 > &lcoords)
{
    auto xyz = this->giveNodeCoordinates();
    auto dn = interp_lin.evaldNdxi(lcoords);

    FloatMatrixF< 2, 2 >jacobianMatrix;
    for ( std::size_t i = 0; i < dn.cols(); i++ ) {
        double x = xyz [ i ] [ 0 ];
        double y = xyz [ i ] [ 1 ];

        jacobianMatrix(0, 0) += dn(0, i) * x;
        jacobianMatrix(0, 1) += dn(0, i) * y;
        jacobianMatrix(1, 0) += dn(1, i) * x;
        jacobianMatrix(1, 1) += dn(1, i) * y;
    }

    // the local axes follow the node order, so the determinant is positive
    return det(jacobianMatrix);
}

void
MITC4Shell::computeEdgeNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords)
{
    FloatArray n_vec;
    this->giveInterpolation()->boundaryEdgeEvalN(n_vec, boundaryID, lcoords, FEIElementGeometryWrapper(this) );
    answer.beNMatrixOf(n_vec, 6);
}


void
MITC4Shell::computeSurfaceNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords)
{
    FloatArray n_vec;
    this->giveInterpolation()->boundarySurfaceEvalN(n_vec, boundaryID, lcoords, FEIElementGeometryWrapper(this) );
    answer.beNMatrixOf(n_vec, 6);
}


//
// io routines
//
#ifdef __OOFEG

void
MITC4Shell :: drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep)
{
    WCRec p [ 4 ];
    GraphicObj *go;

    if ( !gc.testElementGraphicActivity(this) ) {
        return;
    }

    if ( this->isActivated(tStep) ) {
        EASValsSetLineWidth(OOFEG_RAW_GEOMETRY_WIDTH);
        EASValsSetColor( gc.getElementColor() );
        EASValsSetEdgeColor( gc.getElementEdgeColor() );
        EASValsSetEdgeFlag(true);
        EASValsSetFillStyle(FILL_SOLID);
        EASValsSetLayer(OOFEG_RAW_GEOMETRY_LAYER);
        for (int i=0; i<4; i++) {
          p [ i ].x = ( FPNum ) this->giveNode(i+1)->giveCoordinate(1);
          p [ i ].y = ( FPNum ) this->giveNode(i+1)->giveCoordinate(2);
          p [ i ].z = ( FPNum ) this->giveNode(i+1)->giveCoordinate(3);
        }
        go =  CreateQuad3D(p);
        EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | EDGE_COLOR_MASK | EDGE_FLAG_MASK | LAYER_MASK, go);
        EGAttachObject(go, ( EObjectP ) this);
        EMAddGraphicsToModel(ESIModel(), go);
    }
}

void
MITC4Shell :: drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType type)
{
    WCRec p [ 4 ];
    GraphicObj *go;
    double defScale = gc.getDefScale();

    if ( !gc.testElementGraphicActivity(this) ) {
        return;
    }

    if ( this->isActivated(tStep) ) {
        EASValsSetLineWidth(OOFEG_DEFORMED_GEOMETRY_WIDTH);
        EASValsSetColor( gc.getDeformedElementColor() );
        EASValsSetEdgeColor( gc.getElementEdgeColor() );
        EASValsSetEdgeFlag(true);
        EASValsSetFillStyle(FILL_SOLID);
        EASValsSetLayer(OOFEG_DEFORMED_GEOMETRY_LAYER);
        for (int i=0; i<4; i++) {
          p [ i ].x = ( FPNum ) this->giveNode(i+1)->giveUpdatedCoordinate(1, tStep, defScale);
          p [ i ].y = ( FPNum ) this->giveNode(i+1)->giveUpdatedCoordinate(2, tStep, defScale);
          p [ i ].z = ( FPNum ) this->giveNode(i+1)->giveUpdatedCoordinate(3, tStep, defScale);
        }
        go =  CreateQuad3D(p);
        EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | EDGE_COLOR_MASK | EDGE_FLAG_MASK | LAYER_MASK, go);
        EMAddGraphicsToModel(ESIModel(), go);
    }
}

void
MITC4Shell :: drawScalar(oofegGraphicContext &gc, TimeStep *tStep)
{
    int indx, result = 0;
    WCRec p [ 4 ];
    GraphicObj *tr;
    FloatArray v1, v2, v3, v4;
    double s [ 4 ], defScale;
    if ( !gc.testElementGraphicActivity(this) ) {
        return;
    }

    if ( !this->isActivated(tStep) ) {
        return;
    }

    if ( gc.giveIntVarMode() == ISM_recovered ) {
        result += this->giveInternalStateAtNode(v1, gc.giveIntVarType(), gc.giveIntVarMode(), 1, tStep);
        result += this->giveInternalStateAtNode(v2, gc.giveIntVarType(), gc.giveIntVarMode(), 2, tStep);
        result += this->giveInternalStateAtNode(v3, gc.giveIntVarType(), gc.giveIntVarMode(), 3, tStep);
        result += this->giveInternalStateAtNode(v4, gc.giveIntVarType(), gc.giveIntVarMode(), 4, tStep);
    } else if ( gc.giveIntVarMode() == ISM_local ) {
        double tot_w = 0.;
        FloatArray a, v;
        for ( GaussPoint *gp: *this->giveDefaultIntegrationRulePtr() ) {
            this->giveIPValue(a, gp, IST_ShellMomentTensor, tStep);
            v.add(gp->giveWeight(), a);
            tot_w += gp->giveWeight();
        }
        v.times(1. / tot_w);
        v1 = v;
        v2 = v;
        v3 = v;
        v4 = v;
    }

    indx = gc.giveIntVarIndx();

    s [ 0 ] = v1.at(indx);
    s [ 1 ] = v2.at(indx);
    s [ 2 ] = v3.at(indx);
    s [ 3 ] = v4.at(indx);
    EASValsSetLayer(OOFEG_VARPLOT_PATTERN_LAYER);
    if ( gc.getScalarAlgo() == SA_ISO_SURF ) {
        for ( int i = 0; i < 4; i++ ) {
            if ( gc.getInternalVarsDefGeoFlag() ) {
                // use deformed geometry
                defScale = gc.getDefScale();
                p [ i ].x = ( FPNum ) this->giveNode(i + 1)->giveUpdatedCoordinate(1, tStep, defScale);
                p [ i ].y = ( FPNum ) this->giveNode(i + 1)->giveUpdatedCoordinate(2, tStep, defScale);
                p [ i ].z = ( FPNum ) this->giveNode(i + 1)->giveUpdatedCoordinate(3, tStep, defScale);
            } else {
                p [ i ].x = ( FPNum ) this->giveNode(i + 1)->giveCoordinate(1);
                p [ i ].y = ( FPNum ) this->giveNode(i + 1)->giveCoordinate(2);
                p [ i ].z = ( FPNum ) this->giveNode(i + 1)->giveCoordinate(3);
            }
        }
        //     //EASValsSetColor(gc.getYieldPlotColor(ratio));
        gc.updateFringeTableMinMax(s, 3);
        tr =  CreateQuadWD3D(p, s [ 0 ], s [ 1 ], s [ 2 ], s[3]);
        EGWithMaskChangeAttributes(LAYER_MASK, tr);
        EMAddGraphicsToModel(ESIModel(), tr);
    }
}

#endif




} // end namespace oofem
