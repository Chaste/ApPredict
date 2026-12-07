/*

Copyright (c) 2005-2026, University of Oxford.
All rights reserved.

University of Oxford means the Chancellor, Masters and Scholars of the
University of Oxford, having an administrative office at Wellington
Square, Oxford OX1 2JD, UK.

This file is part of Chaste.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.
 * Neither the name of the University of Oxford nor the names of its
   contributors may be used to endorse or promote products derived from this
   software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/

#include "PaceSolver.hpp"

#include "Exception.hpp"
#include "RegularStimulus.hpp"
#include "VectorHelperFunctions.hpp"

/** Maximum number of internal CVODE steps in each part of a pace (as used by SteadyStateRunner). */
static const long MAX_STEPS_PER_PACE_SEGMENT = 100000;

OdeSolution PaceSolver::SolvePacesRecordingInternalSteps(boost::shared_ptr<AbstractCvodeCell> pModel,
                                                         unsigned numPaces)
{
    boost::shared_ptr<RegularStimulus> p_stimulus = boost::dynamic_pointer_cast<RegularStimulus>(pModel->GetStimulusFunction());
    if (!p_stimulus)
    {
        EXCEPTION("PaceSolver only works with cells that have a RegularStimulus set.");
    }

    const double period = p_stimulus->GetPeriod();
    const double stimulus_duration = p_stimulus->GetDuration();
    const double stimulus_start = p_stimulus->GetStartTime();
    const double stimulus_end = stimulus_start + stimulus_duration;
    if (stimulus_start < 0.0 || stimulus_end > period)
    {
        EXCEPTION("PaceSolver needs the stimulus to start and finish within each pace, but it starts at "
                  << stimulus_start << "ms and finishes at " << stimulus_end << "ms, with a period of " << period << "ms.");
    }

    const bool force_reset_setting = pModel->GetForceReset();
    const bool minimal_reset_setting = pModel->GetMinimalReset();
    const long max_steps_setting = pModel->GetMaxSteps();

    pModel->SetForceReset(true); // Re-initialise CVODE at each solve, i.e. at each discontinuity in the stimulus.
    pModel->SetMaxSteps(MAX_STEPS_PER_PACE_SEGMENT);

    OdeSolution solution;
    solution.SetOdeSystemInformation(pModel->GetSystemInformation());
    std::vector<double>& r_times = solution.rGetTimes();
    std::vector<std::vector<double> >& r_states = solution.rGetSolutions();
    r_times.push_back(0.0);
    r_states.push_back(MakeStdVec(pModel->rGetStateVariables()));

    for (unsigned pace = 0; pace < numPaces; pace++)
    {
        const double pace_start = pace * period;
        const double segment_edges[4] = { pace_start, pace_start + stimulus_start, pace_start + stimulus_end, pace_start + period };
        const double segment_max_dt[3] = { period, stimulus_duration, period };

        for (unsigned segment = 0; segment < 3u; segment++)
        {
            if (segment_edges[segment + 1] > segment_edges[segment])
            {
                OdeSolution part = pModel->SolveAndRecordInternalSteps(segment_edges[segment],
                                                                       segment_edges[segment + 1],
                                                                       segment_max_dt[segment]);
                // The first point of each part is the last point of the previous one, so skip it.
                r_times.insert(r_times.end(), part.rGetTimes().begin() + 1, part.rGetTimes().end());
                r_states.insert(r_states.end(), part.rGetSolutions().begin() + 1, part.rGetSolutions().end());
            }
        }
    }
    solution.SetNumberOfTimeSteps(r_times.size() - 1u);

    pModel->SetForceReset(force_reset_setting);
    pModel->SetMinimalReset(minimal_reset_setting);
    pModel->SetMaxSteps(max_steps_setting);

    return solution;
}

std::vector<double> PaceSolver::CalculateVoltageDerivatives(boost::shared_ptr<AbstractCvodeCell> pModel,
                                                            const OdeSolution& rSolution)
{
    const unsigned voltage_index = pModel->GetSystemInformation()->GetStateVariableIndex("membrane_voltage");
    const unsigned num_state_vars = pModel->GetNumberOfStateVariables();
    const std::vector<double>& r_times = rSolution.rGetTimes();
    const std::vector<std::vector<double> >& r_states = rSolution.rGetSolutions();

    N_Vector state = nullptr;
    N_Vector derivatives = nullptr;
    CreateVectorIfEmpty(state, num_state_vars);
    CreateVectorIfEmpty(derivatives, num_state_vars);

    std::vector<double> voltage_derivatives;
    voltage_derivatives.reserve(r_times.size());
    for (unsigned i = 0; i < r_times.size(); i++)
    {
        CopyFromStdVector(r_states[i], state);
        pModel->EvaluateYDerivatives(r_times[i], state, derivatives);
        voltage_derivatives.push_back(GetVectorComponent(derivatives, voltage_index));
    }

    DeleteVector(state);
    DeleteVector(derivatives);
    return voltage_derivatives;
}
