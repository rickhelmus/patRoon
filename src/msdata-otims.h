/*
 * SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
 *
 * SPDX-License-Identifier: GPL-3.0-only
 */

#ifndef PATROON_OTIMS_H
#define PATROON_OTIMS_H

#include <Rcpp.h>

#include "msdata.h"
#include "opentims++/opentims.h"

#include <memory>

class MSReadBackendOTIMS: public MSReadBackend
{
    std::unique_ptr<TimsDataHandle> handle;
    
    void doOpen(const std::string &file) override;
    void doClose(void) override;
    ThreadDataType doGetThreadData(void) const override;
    SpectrumRaw doReadSpectrum(const ThreadDataType &tdata, SpectrumRawTypes::MSLevel MSLevel,
                               const SpectrumRawSelection &scanSel,
                               const SpectrumRawTypes::MobilityRange &mobRange,
                               SpectrumRawTypes::Intensity minIntensityIMS) const override;
    
public:
    MSReadBackendOTIMS(void) : MSReadBackend() { }
};

RCPP_EXPOSED_CLASS(MSReadBackendOTIMS)

#endif
