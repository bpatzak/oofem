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

#include "sm/Batch/lspacekernel.h"
#include "sm/Elements/3D/lspace.h"
#include "fei3dhexalin.h"
#include "feinterpol.h"
#include "node.h"
#include "domain.h"
#include "engngm.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatmatrix.h"
#include "classfactory.h"

#include <cmath>
#include <typeinfo>

namespace oofem {
REGISTER_ElementKernel(LSpaceKernel, "LSpace")

bool
LSpaceKernel :: accepts(Element &e, std::string &reason) const
{
    if ( typeid( e ) != typeid( LSpace ) ) {
        reason = "class derived from LSpace";
        return false;
    }
    LSpace &ls = static_cast< LSpace & >( e );
    if ( ls.giveGeometryMode() != 0 ) {
        reason = "nonlinear geometry";
        return false;
    }
    if ( ls.matRotation ) {
        reason = "material orientation";
        return false;
    }
    if ( ls.reducedShearIntegration ) {
        reason = "reduced shear integration";
        return false;
    }
    if ( ls.giveNumberOfIntegrationRules() != 1 || ls.giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints() != NIP ) {
        reason = "integration other than 2x2x2 points";
        return false;
    }
    if ( ls.getActivityTimeFunctionNumber() ) {
        reason = "activity time function";
        return false;
    }
    FloatMatrix R;
    if ( ls.giveRotationMatrix(R) ) {
        reason = "local coordinate system of the dofs";
        return false;
    }
    if ( ls.giveDomain()->giveEngngModel()->giveFormulation() == AL ) {
        reason = "AL formulation";
        return false;
    }
    return true;
}


void
LSpaceKernel :: initialize(const std::vector< Element * > &elements)
{
    this->coords.resize(elements.size() * 3 * NN);
    for ( std::size_t e = 0; e < elements.size(); e++ ) {
        for ( int a = 0; a < NN; a++ ) {
            const auto &x = elements [ e ]->giveNode(a + 1)->giveCoordinates();
            for ( int i = 0; i < 3; i++ ) {
                this->coords [ e * 3 * NN + 3 * a + i ] = x [ i ];
            }
        }
    }
    // the integration points (the same rule in all elements, see accepts)
    IntegrationRule *ir = elements.front()->giveDefaultIntegrationRulePtr();
    for ( int ip = 0; ip < NIP; ip++ ) {
        GaussPoint *gp = ir->getIntegrationPoint(ip);
        const FloatArray &lc = gp->giveNaturalCoordinates();
        this->dNdxi [ ip ] = FEI3dHexaLin :: evaldNdxi(FloatArrayF< 3 > { lc [ 0 ], lc [ 1 ], lc [ 2 ] });
        this->ipWeights [ ip ] = gp->giveWeight();
    }
}


void
LSpaceKernel :: computeGeometry(int e, double *geo) const
{
    // the steps of FEI3dHexaLin::evaldNdx (FEInterpolation3d::giveJacobianTransposed, det, inv), with the node
    // coordinates as the object oriented path takes them, so that det J and dN/dx are the same
    const double *x = this->coords.data() + ( std::size_t ) e * 3 * NN;
    for ( int ip = 0; ip < NIP; ip++ ) {
        FloatMatrixF< 3, 3 >jacT;
        for ( int a = 0; a < NN; a++ ) {
            for ( int i = 0; i < 3; i++ ) {
                for ( int j = 0; j < 3; j++ ) {
                    jacT(i, j) += this->dNdxi [ ip ](i, a) * x [ 3 * a + j ];
                }
            }
        }
        auto invJT = inv(jacT);
        double *g = geo + ip * GEO_IP;
        for ( int i = 0; i < 3; i++ ) {
            for ( int j = 0; j < 3; j++ ) {
                g [ 3 * i + j ] = invJT(i, j);
            }
        }
        g [ 9 ] = std::fabs( det(jacT) ) * this->ipWeights [ ip ];
    }
}


void
LSpaceKernel :: givedNdx(const double *g, int ip, double d [ 3 ] [ NN ]) const
{
    FloatMatrixF< 3, 3 >invJT;
    for ( int i = 0; i < 3; i++ ) {
        for ( int j = 0; j < 3; j++ ) {
            invJT(i, j) = g [ 3 * i + j ];
        }
    }
    auto dNdx = dot(invJT, this->dNdxi [ ip ]);
    for ( int i = 0; i < 3; i++ ) {
        for ( int a = 0; a < NN; a++ ) {
            d [ i ] [ a ] = dNdx(i, a);
        }
    }
}


void
LSpaceKernel :: computeGradients(const double *geo, const double *ue, double *grad) const
{
    // strains (xx, yy, zz, yz, xz, xy; engineering shear) = B u, B as in Structural3DElement::computeBmatrixAt
    for ( int ip = 0; ip < NIP; ip++ ) {
        double d [ 3 ] [ NN ];
        this->givedNdx(geo + ip * GEO_IP, ip, d);
        const double *dx = d [ 0 ], *dy = d [ 1 ], *dz = d [ 2 ];
        double exx = 0., eyy = 0., ezz = 0., gyz = 0., gxz = 0., gxy = 0.;
        for ( int a = 0; a < NN; a++ ) {
            const double u = ue [ 3 * a ], v = ue [ 3 * a + 1 ], w = ue [ 3 * a + 2 ];
            exx += dx [ a ] * u;
            eyy += dy [ a ] * v;
            ezz += dz [ a ] * w;
            gyz += dz [ a ] * v + dy [ a ] * w;
            gxz += dz [ a ] * u + dx [ a ] * w;
            gxy += dy [ a ] * u + dx [ a ] * v;
        }
        double *g = grad + 6 * ip;
        g [ 0 ] = exx;
        g [ 1 ] = eyy;
        g [ 2 ] = ezz;
        g [ 3 ] = gyz;
        g [ 4 ] = gxz;
        g [ 5 ] = gxy;
    }
}


void
LSpaceKernel :: computeForces(const double *geo, const double *stress, double *fe) const
{
    // f = sum B^T sigma dV
    for ( int i = 0; i < NDOF; i++ ) {
        fe [ i ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        double d [ 3 ] [ NN ];
        this->givedNdx(geo + ip * GEO_IP, ip, d);
        const double *dx = d [ 0 ], *dy = d [ 1 ], *dz = d [ 2 ];
        const double dV = geo [ ip * GEO_IP + 9 ];
        const double *s = stress + 6 * ip;
        const double sxx = s [ 0 ] * dV, syy = s [ 1 ] * dV, szz = s [ 2 ] * dV;
        const double syz = s [ 3 ] * dV, sxz = s [ 4 ] * dV, sxy = s [ 5 ] * dV;
        for ( int a = 0; a < NN; a++ ) {
            fe [ 3 * a ] += dx [ a ] * sxx + dz [ a ] * sxz + dy [ a ] * sxy;
            fe [ 3 * a + 1 ] += dy [ a ] * syy + dz [ a ] * syz + dx [ a ] * sxy;
            fe [ 3 * a + 2 ] += dz [ a ] * szz + dy [ a ] * syz + dx [ a ] * sxz;
        }
    }
}


void
LSpaceKernel :: computeStiffness(const double *geo, const double *D, bool symmetric, FloatMatrix &Ke) const
{
    // K = sum B^T D B dV by 3x3 node blocks K_ab = sum_ip B_a^T (D B_b dV); B_a (6x3) has three nonzeros per column:
    // u: rows xx (dN/dx), xz (dN/dz), xy (dN/dy); v: yy (dN/dy), yz (dN/dz), xy (dN/dx); w: zz (dN/dz), yz (dN/dy), xz (dN/dx).
    // First D B_b dV for all IPs and nodes, then each block summed over the IPs in registers (instead of adding every
    // IP's contribution into the element matrix in memory).
    double dN [ NIP ] [ 3 ] [ NN ];
    double DB [ NIP ] [ NN ] [ 6 ] [ 3 ];
    for ( int ip = 0; ip < NIP; ip++ ) {
        this->givedNdx(geo + ip * GEO_IP, ip, dN [ ip ]);
        const double dV = geo [ ip * GEO_IP + 9 ];
        const double *Dm = D + 36 * ip;
        for ( int b = 0; b < NN; b++ ) {
            const double x = dN [ ip ] [ 0 ] [ b ] * dV, y = dN [ ip ] [ 1 ] [ b ] * dV, z = dN [ ip ] [ 2 ] [ b ] * dV;
            for ( int r = 0; r < 6; r++ ) {
                const double *d = Dm + 6 * r;
                DB [ ip ] [ b ] [ r ] [ 0 ] = d [ 0 ] * x + d [ 4 ] * z + d [ 5 ] * y;
                DB [ ip ] [ b ] [ r ] [ 1 ] = d [ 1 ] * y + d [ 3 ] * z + d [ 5 ] * x;
                DB [ ip ] [ b ] [ r ] [ 2 ] = d [ 2 ] * z + d [ 3 ] * y + d [ 4 ] * x;
            }
        }
    }

    Ke.resize(NDOF, NDOF);
    for ( int b = 0; b < NN; b++ ) {
        // symmetric: the blocks a <= b, mirrored
        const int aEnd = symmetric ? b + 1 : NN;
        for ( int a = 0; a < aEnd; a++ ) {
            double k [ 3 ] [ 3 ] = { };
            for ( int ip = 0; ip < NIP; ip++ ) {
                const double xa = dN [ ip ] [ 0 ] [ a ], ya = dN [ ip ] [ 1 ] [ a ], za = dN [ ip ] [ 2 ] [ a ];
                const double ( *g ) [ 3 ] = DB [ ip ] [ b ];
                for ( int c = 0; c < 3; c++ ) {
                    k [ 0 ] [ c ] += xa * g [ 0 ] [ c ] + za * g [ 4 ] [ c ] + ya * g [ 5 ] [ c ];
                    k [ 1 ] [ c ] += ya * g [ 1 ] [ c ] + za * g [ 3 ] [ c ] + xa * g [ 5 ] [ c ];
                    k [ 2 ] [ c ] += za * g [ 2 ] [ c ] + ya * g [ 3 ] [ c ] + xa * g [ 4 ] [ c ];
                }
            }
            for ( int r = 0; r < 3; r++ ) {
                for ( int c = 0; c < 3; c++ ) {
                    Ke(3 * a + r, 3 * b + c) = k [ r ] [ c ];
                    if ( symmetric && a != b ) {
                        Ke(3 * b + c, 3 * a + r) = k [ r ] [ c ];
                    }
                }
            }
        }
    }
}
} // end namespace oofem
