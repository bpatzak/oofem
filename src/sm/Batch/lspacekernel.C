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
        auto d = FEI3dHexaLin :: evaldNdxi(FloatArrayF< 3 > { lc [ 0 ], lc [ 1 ], lc [ 2 ] });
        for ( int i = 0; i < 3; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                this->dNdxi [ ip ] [ i ] [ a ] = d(i, a);
            }
        }
        this->ipWeights [ ip ] = gp->giveWeight();
    }
}


/*
 * The loops of the kernel over a group of W = BatchLanes elements. Arrays interleave the lanes (value k of lane l at
 * [k * W + l]); every lane makes the operations of the scalar evaluation of one element in the same order, so the
 * results do not depend on the lane, on the group size or on the instruction set (the clones are compiled without
 * FMA, see OOFEM_BATCH_CLONES).
 */
namespace {
const int W = BatchLanes, NN = LSpaceKernel :: NN, NIP = LSpaceKernel :: NIP, NDOF = LSpaceKernel :: NDOF,
          GEO_IP = LSpaceKernel :: GEO_IP;
typedef double DNdxi[ NIP ] [ 3 ] [ NN ];

/// Geometry data (see LSpaceKernel) from the node coordinates x (3 NN x W).
OOFEM_BATCH_CLONES void
lspaceGeometry(const DNdxi &dNdxi, const double *weights, const double *x, double *geo)
{
    // the steps of FEI3dHexaLin::evaldNdx: J^T (FEInterpolation3d::giveJacobianTransposed), det and inv as in
    // FloatMatrixF (det, inv_33)
    for ( int ip = 0; ip < NIP; ip++ ) {
        double m [ 3 ] [ 3 ] [ W ] = { };
        for ( int a = 0; a < NN; a++ ) {
            for ( int i = 0; i < 3; i++ ) {
                const double n = dNdxi [ ip ] [ i ] [ a ];
                for ( int j = 0; j < 3; j++ ) {
                    for ( int l = 0; l < W; l++ ) {
                        m [ i ] [ j ] [ l ] += n * x [ ( 3 * a + j ) * W + l ];
                    }
                }
            }
        }
        double *g = geo + ip * GEO_IP * W;
        for ( int l = 0; l < W; l++ ) {
            const double m00 = m [ 0 ] [ 0 ] [ l ], m01 = m [ 0 ] [ 1 ] [ l ], m02 = m [ 0 ] [ 2 ] [ l ];
            const double m10 = m [ 1 ] [ 0 ] [ l ], m11 = m [ 1 ] [ 1 ] [ l ], m12 = m [ 1 ] [ 2 ] [ l ];
            const double m20 = m [ 2 ] [ 0 ] [ l ], m21 = m [ 2 ] [ 1 ] [ l ], m22 = m [ 2 ] [ 2 ] [ l ];
            const double d = m00 * m11 * m22 + m01 * m12 * m20 +
                             m02 * m10 * m21 - m02 * m11 * m20 -
                             m12 * m21 * m00 - m22 * m01 * m10;
            g [ 0 * W + l ] = ( m11 * m22 - m12 * m21 ) / d;
            g [ 3 * W + l ] = ( m12 * m20 - m10 * m22 ) / d;
            g [ 6 * W + l ] = ( m10 * m21 - m11 * m20 ) / d;
            g [ 1 * W + l ] = ( m02 * m21 - m01 * m22 ) / d;
            g [ 4 * W + l ] = ( m00 * m22 - m02 * m20 ) / d;
            g [ 7 * W + l ] = ( m01 * m20 - m00 * m21 ) / d;
            g [ 2 * W + l ] = ( m01 * m12 - m02 * m11 ) / d;
            g [ 5 * W + l ] = ( m02 * m10 - m00 * m12 ) / d;
            g [ 8 * W + l ] = ( m00 * m11 - m01 * m10 ) / d;
            g [ 9 * W + l ] = std::fabs(d) * weights [ ip ];
        }
    }
}


/// dN/dx = J^-T dN/dxi at integration point ip (as FloatMatrixF dot) from its geometry data g.
inline void
lspacedNdx(const DNdxi &dNdxi, int ip, const double *g, double d [ 3 ] [ NN ] [ W ])
{
    for ( int i = 0; i < 3; i++ ) {
        for ( int a = 0; a < NN; a++ ) {
            double c [ W ] = { };
            for ( int k = 0; k < 3; k++ ) {
                const double n = dNdxi [ ip ] [ k ] [ a ];
                for ( int l = 0; l < W; l++ ) {
                    c [ l ] += g [ ( 3 * i + k ) * W + l ] * n;
                }
            }
            for ( int l = 0; l < W; l++ ) {
                d [ i ] [ a ] [ l ] = c [ l ];
            }
        }
    }
}


OOFEM_BATCH_CLONES void
lspaceGradients(const DNdxi &dNdxi, const double *geo, const double *ue, double *grad)
{
    // strains (xx, yy, zz, yz, xz, xy; engineering shear) = B u, B as in Structural3DElement::computeBmatrixAt
    for ( int ip = 0; ip < NIP; ip++ ) {
        double d [ 3 ] [ NN ] [ W ];
        lspacedNdx(dNdxi, ip, geo + ip * GEO_IP * W, d);
        double exx [ W ] = { }, eyy [ W ] = { }, ezz [ W ] = { }, gyz [ W ] = { }, gxz [ W ] = { }, gxy [ W ] = { };
        for ( int a = 0; a < NN; a++ ) {
            const double *dx = d [ 0 ] [ a ], *dy = d [ 1 ] [ a ], *dz = d [ 2 ] [ a ];
            for ( int l = 0; l < W; l++ ) {
                const double u = ue [ 3 * a * W + l ], v = ue [ ( 3 * a + 1 ) * W + l ], w = ue [ ( 3 * a + 2 ) * W + l ];
                exx [ l ] += dx [ l ] * u;
                eyy [ l ] += dy [ l ] * v;
                ezz [ l ] += dz [ l ] * w;
                gyz [ l ] += dz [ l ] * v + dy [ l ] * w;
                gxz [ l ] += dz [ l ] * u + dx [ l ] * w;
                gxy [ l ] += dy [ l ] * u + dx [ l ] * v;
            }
        }
        double *g = grad + 6 * W * ip;
        for ( int l = 0; l < W; l++ ) {
            g [ 0 * W + l ] = exx [ l ];
            g [ 1 * W + l ] = eyy [ l ];
            g [ 2 * W + l ] = ezz [ l ];
            g [ 3 * W + l ] = gyz [ l ];
            g [ 4 * W + l ] = gxz [ l ];
            g [ 5 * W + l ] = gxy [ l ];
        }
    }
}


OOFEM_BATCH_CLONES void
lspaceForces(const DNdxi &dNdxi, const double *geo, const double *stress, double *fe)
{
    // f = sum B^T sigma dV
    for ( int i = 0; i < NDOF * W; i++ ) {
        fe [ i ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        const double *g = geo + ip * GEO_IP * W;
        double d [ 3 ] [ NN ] [ W ];
        lspacedNdx(dNdxi, ip, g, d);
        const double *s = stress + 6 * W * ip;
        double sxx [ W ], syy [ W ], szz [ W ], syz [ W ], sxz [ W ], sxy [ W ];
        for ( int l = 0; l < W; l++ ) {
            const double dV = g [ 9 * W + l ];
            sxx [ l ] = s [ 0 * W + l ] * dV;
            syy [ l ] = s [ 1 * W + l ] * dV;
            szz [ l ] = s [ 2 * W + l ] * dV;
            syz [ l ] = s [ 3 * W + l ] * dV;
            sxz [ l ] = s [ 4 * W + l ] * dV;
            sxy [ l ] = s [ 5 * W + l ] * dV;
        }
        for ( int a = 0; a < NN; a++ ) {
            const double *dx = d [ 0 ] [ a ], *dy = d [ 1 ] [ a ], *dz = d [ 2 ] [ a ];
            double *f = fe + 3 * a * W;
            for ( int l = 0; l < W; l++ ) {
                f [ l ] += dx [ l ] * sxx [ l ] + dz [ l ] * sxz [ l ] + dy [ l ] * sxy [ l ];
                f [ W + l ] += dy [ l ] * syy [ l ] + dz [ l ] * syz [ l ] + dx [ l ] * sxy [ l ];
                f [ 2 * W + l ] += dz [ l ] * szz [ l ] + dy [ l ] * syz [ l ] + dx [ l ] * sxz [ l ];
            }
        }
    }
}


OOFEM_BATCH_CLONES void
lspaceStiffness(const DNdxi &dNdxi, const double *geo, const double *D, bool symmetric, double *Ke)
{
    // K = sum B^T D B dV by 3x3 node blocks K_ab = sum_ip B_a^T (D B_b dV); B_a (6x3) has three nonzeros per column:
    // u: rows xx (dN/dx), xz (dN/dz), xy (dN/dy); v: yy (dN/dy), yz (dN/dz), xy (dN/dx); w: zz (dN/dz), yz (dN/dy), xz (dN/dx).
    // For each column block b, D B_b dV at all IPs, then the blocks K_ab summed over the IPs.
    double dN [ NIP ] [ 3 ] [ NN ] [ W ];
    for ( int ip = 0; ip < NIP; ip++ ) {
        lspacedNdx(dNdxi, ip, geo + ip * GEO_IP * W, dN [ ip ]);
    }
    for ( int b = 0; b < NN; b++ ) {
        double DB [ NIP ] [ 6 ] [ 3 ] [ W ];
        for ( int ip = 0; ip < NIP; ip++ ) {
            const double *g = geo + ip * GEO_IP * W;
            const double *Dm = D + 36 * W * ip;
            for ( int r = 0; r < 6; r++ ) {
                const double *d = Dm + 6 * W * r;
                for ( int l = 0; l < W; l++ ) {
                    const double dV = g [ 9 * W + l ];
                    const double x = dN [ ip ] [ 0 ] [ b ] [ l ] * dV, y = dN [ ip ] [ 1 ] [ b ] [ l ] * dV,
                                 z = dN [ ip ] [ 2 ] [ b ] [ l ] * dV;
                    DB [ ip ] [ r ] [ 0 ] [ l ] = d [ 0 * W + l ] * x + d [ 4 * W + l ] * z + d [ 5 * W + l ] * y;
                    DB [ ip ] [ r ] [ 1 ] [ l ] = d [ 1 * W + l ] * y + d [ 3 * W + l ] * z + d [ 5 * W + l ] * x;
                    DB [ ip ] [ r ] [ 2 ] [ l ] = d [ 2 * W + l ] * z + d [ 3 * W + l ] * y + d [ 4 * W + l ] * x;
                }
            }
        }
        // symmetric: the blocks a <= b, mirrored
        const int aEnd = symmetric ? b + 1 : NN;
        for ( int a = 0; a < aEnd; a++ ) {
            double k [ 3 ] [ 3 ] [ W ] = { };
            for ( int ip = 0; ip < NIP; ip++ ) {
                const double *xa = dN [ ip ] [ 0 ] [ a ], *ya = dN [ ip ] [ 1 ] [ a ], *za = dN [ ip ] [ 2 ] [ a ];
                const double ( *g ) [ 3 ] [ W ] = DB [ ip ];
                for ( int c = 0; c < 3; c++ ) {
                    for ( int l = 0; l < W; l++ ) {
                        k [ 0 ] [ c ] [ l ] += xa [ l ] * g [ 0 ] [ c ] [ l ] + za [ l ] * g [ 4 ] [ c ] [ l ] + ya [ l ] * g [ 5 ] [ c ] [ l ];
                        k [ 1 ] [ c ] [ l ] += ya [ l ] * g [ 1 ] [ c ] [ l ] + za [ l ] * g [ 3 ] [ c ] [ l ] + xa [ l ] * g [ 5 ] [ c ] [ l ];
                        k [ 2 ] [ c ] [ l ] += za [ l ] * g [ 2 ] [ c ] [ l ] + ya [ l ] * g [ 3 ] [ c ] [ l ] + xa [ l ] * g [ 4 ] [ c ] [ l ];
                    }
                }
            }
            for ( int r = 0; r < 3; r++ ) {
                for ( int c = 0; c < 3; c++ ) {
                    for ( int l = 0; l < W; l++ ) {
                        Ke [ ( ( 3 * a + r ) * NDOF + 3 * b + c ) * W + l ] = k [ r ] [ c ] [ l ];
                    }
                    if ( symmetric && a != b ) {
                        for ( int l = 0; l < W; l++ ) {
                            Ke [ ( ( 3 * b + c ) * NDOF + 3 * a + r ) * W + l ] = k [ r ] [ c ] [ l ];
                        }
                    }
                }
            }
        }
    }
}
} // end anonymous namespace


void
LSpaceKernel :: computeGeometry(const int *elements, double *geo) const
{
    // the node coordinates of the lanes (as the object oriented path takes them)
    double x [ 3 * NN * W ];
    for ( int l = 0; l < W; l++ ) {
        const double *xe = this->coords.data() + ( std::size_t ) elements [ l ] * 3 * NN;
        for ( int k = 0; k < 3 * NN; k++ ) {
            x [ k * W + l ] = xe [ k ];
        }
    }
    lspaceGeometry(this->dNdxi, this->ipWeights, x, geo);
}


void
LSpaceKernel :: computeGradients(const double *geo, const double *ue, double *grad) const
{
    lspaceGradients(this->dNdxi, geo, ue, grad);
}


void
LSpaceKernel :: computeForces(const double *geo, const double *stress, double *fe) const
{
    lspaceForces(this->dNdxi, geo, stress, fe);
}


void
LSpaceKernel :: computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const
{
    lspaceStiffness(this->dNdxi, geo, D, symmetric, Ke);
}
} // end namespace oofem
