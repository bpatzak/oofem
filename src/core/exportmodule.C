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

#include "exportmodule.h"
#include "timestep.h"
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatmatrixf.h"

#include <cstdarg>
#include <cmath>


namespace oofem {
ExportModule :: ExportModule(int n, EngngModel *e) : tstep_all_out_flag(false), tstep_step_out(0), tsteps_out(),
    tstep_substeps_out_flag(false), domain_all_flag(false), domainMask(), regionSets(), defaultElementSet(0, nullptr)
{
    this->number = n;
    emodel = e;
    regionSets.resize(0);
    timeScale = 1.;
    pythonExport = false;
}


ExportModule :: ~ExportModule()
{ }


void
ExportModule :: initializeFrom(const std::shared_ptr<InputRecord>& ir)
{
    tstep_all_out_flag = ir->hasField(_IFT_ExportModule_tstepall);

    tstep_step_out = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, tstep_step_out, _IFT_ExportModule_tstepstep);

    IR_GIVE_OPTIONAL_FIELD(ir, tsteps_out, _IFT_ExportModule_tstepsout);

    tstep_substeps_out_flag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, tstep_substeps_out_flag, _IFT_ExportModule_subtstepsout);

    IR_GIVE_OPTIONAL_FIELD(ir, pythonExport, _IFT_ExportModule_pythonexport);
    
    domain_all_flag = ir->hasField(_IFT_ExportModule_domainall);

    if ( !domain_all_flag ) {
        domainMask.clear();
        IR_GIVE_OPTIONAL_FIELD(ir, domainMask, _IFT_ExportModule_domainmask);
    }

    IR_GIVE_OPTIONAL_FIELD(ir, regionSets, _IFT_ExportModule_regionsets); // Macro

    IR_GIVE_OPTIONAL_FIELD(ir, timeScale, _IFT_ExportModule_timescale); // Macro

    ipFrame = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, ipFrame, _IFT_ExportModule_ipcs);
    if ( ipFrame < 0 || ipFrame > 2 ) {
        throw ValueInputException(ir, _IFT_ExportModule_ipcs, "0 (global), 1 (element) or 2 (material) expected");
    }
    regionIPFrames.clear();
    IR_GIVE_OPTIONAL_FIELD(ir, regionIPFrames, _IFT_ExportModule_regionipcs);
    if ( regionIPFrames.giveSize() ) {
        int nregions = regionSets.isEmpty() ? 1 : regionSets.giveSize();
        if ( regionIPFrames.giveSize() != nregions ) {
            throw ValueInputException(ir, _IFT_ExportModule_regionipcs, "one frame per region of regionsets expected");
        }
        for ( int i = 1; i <= nregions; i++ ) {
            if ( regionIPFrames.at(i) < 0 || regionIPFrames.at(i) > 2 ) {
                throw ValueInputException(ir, _IFT_ExportModule_regionipcs, "0 (global), 1 (element) or 2 (material) expected");
            }
            // a region is found by its set (giveRegionFrame(Set &)), so a set cannot have two frames
            for ( int j = 1; j < i; j++ ) {
                if ( regionSets.at(i) == regionSets.at(j) && regionIPFrames.at(i) != regionIPFrames.at(j) ) {
                    throw ValueInputException(ir, _IFT_ExportModule_regionipcs, "a set repeated in regionsets with different frames");
                }
            }
        }
    }
    regionFrameChecked.clear();
}


namespace {
/// Whether two sets of axes differ (beyond a tolerance for the rounding of their computation).
bool differ(const FloatMatrixF< 3, 3 > &a, const FloatMatrixF< 3, 3 > &b)
{
    for ( int i = 0; i < 3; i++ ) {
        for ( int j = 0; j < 3; j++ ) {
            if ( fabs( a(i, j) - b(i, j) ) > 1.e-6 ) {
                return true;
            }
        }
    }
    return false;
}
}

IPValueFrame
ExportModule :: giveRegionFrame(int i)
{
    int frame = regionIPFrames.giveSize() ? regionIPFrames.at(i) : ipFrame;
    if ( frame != ( int ) IPValueFrame :: Global && !regionFrameChecked.contains(i) ) {
        regionFrameChecked.followedBy(i);
        // the axes of the frame at the first integration point of each element, compared with the first element
        // (a warning only: the axes are not checked at the other points, and not again after a change of the mesh)
        Domain *d = emodel->giveDomain(1);
        FloatMatrixF< 3, 3 >ref, axes;
        int refElem = 0;
        for ( int ielem : giveRegionSet(i)->giveElementList() ) {
            Element *elem = d->giveElement(ielem);
            IntegrationRule *iRule = elem->giveDefaultIntegrationRulePtr();
            if ( !iRule || iRule->giveNumberOfIntegrationPoints() == 0 ||
                 !elem->giveIPValueFrameAxesAt(axes, iRule->getIntegrationPoint(0), ( IPValueFrame ) frame) ) {
                continue;
            }
            if ( !refElem ) {
                ref = axes;
                refElem = ielem;
            } else if ( differ(axes, ref) ) {
                OOFEM_WARNING("%s %d: the %s axes of element %d differ from those of element %d in region %d; the values "
                              "in this frame are not averaged in the same axes (use the global frame, ipcs 0)",
                              this->giveClassName(), this->number, frame == ( int ) IPValueFrame :: Element ? "element" : "material",
                              d->giveElement(ielem)->giveLabel(), d->giveElement(refElem)->giveLabel(), i);
                break;
            }
        }
    }
    return ( IPValueFrame ) frame;
}


IPValueFrame
ExportModule :: giveRegionFrame(Set &region)
{
    for ( int i = 1; i <= this->giveNumberOfRegions(); i++ ) {
        if ( this->giveRegionSet(i) == & region ) {
            return this->giveRegionFrame(i);
        }
    }
    return ( IPValueFrame ) ipFrame;
}

void ExportModule :: initialize(){
  initializeElementSet();
}

void ExportModule :: initializeElementSet(){
    if ( regionSets.isEmpty() ){
        // default: whole domain region
        defaultElementSet.clear();
        defaultElementSet.setDomain(emodel->giveDomain(1));
        defaultElementSet.addAllElements();
    }
}


int ExportModule :: giveNumberOfRegions()
{
    // Returns number of regions (aka sets)
  if (regionSets.isEmpty())
    return 1; // defaultElementSet
  else 
    return this->regionSets.giveSize();
}

Set *ExportModule :: giveRegionSet(int i)
{
  if (regionSets.isEmpty()) {
    return & this->defaultElementSet;
  }  else {
    int setid = regionSets.at(i);
    if ( setid > 0 ) {
        return emodel->giveDomain(1)->giveSet(setid);
    } else {
        OOFEM_ERROR ("Bad set index");
    }
  }
}

std :: string
ExportModule :: giveOutputBaseFileName(TimeStep *tStep)
{
    char fext [ 100 ];

    if ( this->testSubStepOutput() ) {
        // include tStep version in output file name
        if ( this->emodel->isParallel() && this->emodel->giveNumberOfProcesses() > 1 ) {
            sprintf( fext, "_%03d.m%d.%d.%d", emodel->giveRank(), this->number, tStep->giveNumber(), tStep->giveSubStepNumber() );
        } else {
            sprintf( fext, ".m%d.%d.%d", this->number, tStep->giveNumber(), tStep->giveSubStepNumber() );
        }
        return this->emodel->giveOutputBaseFileName() + fext;
    } else {
        if ( this->emodel->isParallel() && this->emodel->giveNumberOfProcesses() > 1 ) {
            sprintf( fext, "_%03d.m%d.%d", emodel->giveRank(), this->number, tStep->giveNumber() );
        } else {
            sprintf( fext, ".m%d.%d", this->number, tStep->giveNumber() );
        }
        return this->emodel->giveOutputBaseFileName() + fext;
    }
}

bool
ExportModule :: testTimeStepOutput(TimeStep *tStep)
{
    if ( tstep_all_out_flag ) {
        return true;
    }

    if ( tstep_step_out ) {
        //if (((tStep->giveNumber()-emodel->giveNumberOfFirstStep()) % tstep_step_out) == 0) return 1;
        if ( ( ( tStep->giveNumber() ) % tstep_step_out ) == 0 ) {
            return 1;
        }
    }

    for ( auto &step: tsteps_out ) {
        // test if INCLUDED
        if ( step.test( tStep->giveNumber() ) ) {
            return true;
        }
    }

    return 0;
}

bool
ExportModule :: testDomainOutput(int n)
{
    if ( domain_all_flag ) {
        return true;
    }

    return domainMask.findFirstIndexOf(n);
}

std :: string ExportModule :: errorInfo(const char *func) const
{
    return std :: string(this->giveClassName()) + "::" + func;
}
} // end namespace oofem
