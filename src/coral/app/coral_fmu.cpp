/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/
// REEF3D::CORAL: the functions of FMI 2.0 for co-simulation (the shared library in an exported FMU, make coral_fmu; the
// export: io/coral_fmu_export.h). The types and names are those of the standard (fmi2TypesPlatform.h, fmi2FunctionTypes.h).

#include"coral/core/coral_parallel.h"
#include"coral/io/coral_fmu_export.h"
#include"coral/io/coral_runner.h"
#include<algorithm>
#include<cctype>
#include<cmath>
#include<cstring>
#include<exception>
#include<memory>
#include<stdexcept>
#include<string>
#include<vector>

#define CORAL_FMI extern "C" __attribute__((visibility("default")))

using fmi2Component = void*;
using fmi2ComponentEnvironment = void*;
using fmi2FMUstate = void*;
using fmi2ValueReference = unsigned int;
using fmi2Real = double;
using fmi2Integer = int;
using fmi2Boolean = int;
using fmi2String = const char*;
using fmi2Byte = char;
enum fmi2Status {fmi2OK, fmi2Warning, fmi2Discard, fmi2Error, fmi2Fatal, fmi2Pending};
enum fmi2Type {fmi2ModelExchange, fmi2CoSimulation};
enum fmi2StatusKind {fmi2DoStepStatus, fmi2PendingStatus, fmi2LastSuccessfulTime, fmi2Terminated};
struct fmi2CallbackFunctions
{
    void (*logger)(fmi2ComponentEnvironment, fmi2String, fmi2Status, fmi2String, fmi2String, ...);
    void *(*allocateMemory)(size_t, size_t);
    void (*freeMemory)(void*);
    void (*stepFinished)(fmi2ComponentEnvironment, fmi2Status);
    fmi2ComponentEnvironment componentEnvironment;
};

namespace
{
    struct unit
    {
        std::string name, file;
        fmi2CallbackFunctions f{};
        std::unique_ptr<coral::case_runner> r;
        std::vector<int> out;
        std::vector<double> v;
        bool fresh = false;              // v belongs to the present state

        void make()
        {
            r = std::make_unique<coral::case_runner>(file);
            out = r->selected();
            fresh = false;
            coral::set_threads(std::max(1, r->c.run.threads));
        }
        void log(fmi2Status s, const std::string &t) const
        {
            if(f.logger) f.logger(f.componentEnvironment, name.c_str(), s, s == fmi2OK ? "logAll" : "logStatusError", "%s", t.c_str());
        }
    };

    template<class F>
    fmi2Status run(fmi2Component c, F g)
    {
        unit *u = static_cast<unit*>(c);
        if(!u) return fmi2Error;
        try {return g(*u);}
        catch(const std::exception &e) {u->log(fmi2Error, e.what());}
        return fmi2Error;
    }

    // the folder of a file URI (file:///a/b, file:/a/b, file://localhost/a/b) or a plain path; %20 and the like decoded
    std::string path_of(const std::string &uri)
    {
        std::string p = uri;
        if(p.rfind("file:", 0) == 0)
        {
            p = p.substr(5);
            if(p.rfind("//", 0) == 0) {const size_t k = p.find('/', 2); p = k == std::string::npos ? "" : p.substr(k);}
        }
        std::string q;
        for(size_t i=0; i<p.size(); ++i)
        {
            if(p[i]=='%' && i+2 < p.size() && std::isxdigit((unsigned char)p[i+1]) && std::isxdigit((unsigned char)p[i+2]))
            {
                q.push_back((char)std::stoi(p.substr(i+1, 2), nullptr, 16));
                i += 2;
            }
            else q.push_back(p[i]);
        }
        while(q.size() > 1 && q.back()=='/') q.pop_back();
        return q;
    }
}

CORAL_FMI fmi2String fmi2GetTypesPlatform() {return "default";}
CORAL_FMI fmi2String fmi2GetVersion() {return "2.0";}
CORAL_FMI fmi2Status fmi2SetDebugLogging(fmi2Component, fmi2Boolean, size_t, const fmi2String*) {return fmi2OK;}

CORAL_FMI fmi2Component fmi2Instantiate(fmi2String name, fmi2Type type, fmi2String guid, fmi2String resources, const fmi2CallbackFunctions *f,
                                        fmi2Boolean, fmi2Boolean)
{
    auto u = std::make_unique<unit>();
    if(name) u->name = name;
    if(f) u->f = *f;
    try
    {
        if(type != fmi2CoSimulation) throw std::runtime_error("CORAL is an FMU for co-simulation");
        if(!resources) throw std::runtime_error("no place of the resources given");
        u->file = path_of(resources) + "/coral.txt";
        if(guid && coral::fmu_guid(u->file) != guid) throw std::runtime_error("the description (guid) does not belong to this library and input");
        u->make();
        return u.release();
    }
    catch(const std::exception &e) {u->log(fmi2Error, e.what());}
    return nullptr;
}

CORAL_FMI void fmi2FreeInstance(fmi2Component c) {delete static_cast<unit*>(c);}

CORAL_FMI fmi2Status fmi2SetupExperiment(fmi2Component c, fmi2Boolean, fmi2Real, fmi2Real start, fmi2Boolean, fmi2Real)
{
    return run(c, [&](unit &u)
    {
        if(std::fabs(start - u.r->time()) > 1.0e-9) {u.log(fmi2Error, "the start time is that of the input file"); return fmi2Error;}
        return fmi2OK;
    });
}

CORAL_FMI fmi2Status fmi2EnterInitializationMode(fmi2Component c) {return c ? fmi2OK : fmi2Error;}

CORAL_FMI fmi2Status fmi2ExitInitializationMode(fmi2Component c)
{
    return run(c, [](unit &u) {if(!u.r->started()) u.r->start(); u.fresh = false; return fmi2OK;});
}

CORAL_FMI fmi2Status fmi2Terminate(fmi2Component) {return fmi2OK;}
CORAL_FMI fmi2Status fmi2Reset(fmi2Component c) {return run(c, [](unit &u) {u.make(); return fmi2OK;});}

CORAL_FMI fmi2Status fmi2GetReal(fmi2Component c, const fmi2ValueReference *vr, size_t n, fmi2Real *x)
{
    return run(c, [&](unit &u)
    {
        for(size_t i=0; i<n; ++i)
        {
            if(vr[i] < u.r->c.inputs.size()) {x[i] = u.r->c.inputs[vr[i]].value; continue;}
            if(vr[i] == 999999) {x[i] = u.r->time(); continue;}
            const size_t k = vr[i] - coral::fmu_first_output;
            if(vr[i] < coral::fmu_first_output || k >= u.out.size()) {u.log(fmi2Error, "unknown value reference"); return fmi2Error;}
            if(!u.fresh)
            {
                u.r->values(u.v);
                u.fresh = true;
            }
            x[i] = u.v[u.out[k]];
        }
        return fmi2OK;
    });
}

CORAL_FMI fmi2Status fmi2SetReal(fmi2Component c, const fmi2ValueReference *vr, size_t n, const fmi2Real *x)
{
    return run(c, [&](unit &u)
    {
        for(size_t i=0; i<n; ++i)
        {
            if(vr[i] >= u.r->c.inputs.size()) {u.log(fmi2Error, "only inputs can be set"); return fmi2Error;}
            if(u.r->c.inputs[vr[i]].value != x[i]) {u.r->c.inputs[vr[i]].set(x[i]); u.fresh = false;}
        }
        return fmi2OK;
    });
}

CORAL_FMI fmi2Status fmi2GetInteger(fmi2Component, const fmi2ValueReference*, size_t n, fmi2Integer*) {return n ? fmi2Error : fmi2OK;}
CORAL_FMI fmi2Status fmi2GetBoolean(fmi2Component, const fmi2ValueReference*, size_t n, fmi2Boolean*) {return n ? fmi2Error : fmi2OK;}
CORAL_FMI fmi2Status fmi2GetString(fmi2Component, const fmi2ValueReference*, size_t n, fmi2String*) {return n ? fmi2Error : fmi2OK;}
CORAL_FMI fmi2Status fmi2SetInteger(fmi2Component, const fmi2ValueReference*, size_t n, const fmi2Integer*) {return n ? fmi2Error : fmi2OK;}
CORAL_FMI fmi2Status fmi2SetBoolean(fmi2Component, const fmi2ValueReference*, size_t n, const fmi2Boolean*) {return n ? fmi2Error : fmi2OK;}
CORAL_FMI fmi2Status fmi2SetString(fmi2Component, const fmi2ValueReference*, size_t n, const fmi2String*) {return n ? fmi2Error : fmi2OK;}

CORAL_FMI fmi2Status fmi2GetFMUstate(fmi2Component c, fmi2FMUstate *s)
{
    return run(c, [&](unit &u)
    {
        if(!*s) *s = new std::vector<double>;
        auto *v = static_cast<std::vector<double>*>(*s);
        v->clear();
        u.r->save_state(*v);
        return fmi2OK;
    });
}

CORAL_FMI fmi2Status fmi2SetFMUstate(fmi2Component c, fmi2FMUstate s)
{
    return run(c, [&](unit &u)
    {
        u.fresh = false;
        return s && u.r->load_state(*static_cast<std::vector<double>*>(s)) ? fmi2OK : fmi2Error;
    });
}

CORAL_FMI fmi2Status fmi2FreeFMUstate(fmi2Component, fmi2FMUstate *s)
{
    if(s) {delete static_cast<std::vector<double>*>(*s); *s = nullptr;}
    return fmi2OK;
}

CORAL_FMI fmi2Status fmi2SerializedFMUstateSize(fmi2Component, fmi2FMUstate s, size_t *n)
{
    *n = static_cast<std::vector<double>*>(s)->size()*sizeof(double);
    return fmi2OK;
}

CORAL_FMI fmi2Status fmi2SerializeFMUstate(fmi2Component, fmi2FMUstate s, fmi2Byte *b, size_t n)
{
    const auto *v = static_cast<std::vector<double>*>(s);
    if(n < v->size()*sizeof(double)) return fmi2Error;
    std::memcpy(b, v->data(), v->size()*sizeof(double));
    return fmi2OK;
}

CORAL_FMI fmi2Status fmi2DeSerializeFMUstate(fmi2Component, const fmi2Byte *b, size_t n, fmi2FMUstate *s)
{
    if(!*s) *s = new std::vector<double>;
    auto *v = static_cast<std::vector<double>*>(*s);
    v->resize(n/sizeof(double));
    std::memcpy(v->data(), b, v->size()*sizeof(double));
    return fmi2OK;
}

CORAL_FMI fmi2Status fmi2GetDirectionalDerivative(fmi2Component, const fmi2ValueReference*, size_t, const fmi2ValueReference*, size_t, const fmi2Real*,
                                                  fmi2Real*) {return fmi2Error;}
CORAL_FMI fmi2Status fmi2SetRealInputDerivatives(fmi2Component, const fmi2ValueReference*, size_t, const fmi2Integer*, const fmi2Real*) {return fmi2Error;}
CORAL_FMI fmi2Status fmi2GetRealOutputDerivatives(fmi2Component, const fmi2ValueReference*, size_t, const fmi2Integer*, fmi2Real*) {return fmi2Error;}

CORAL_FMI fmi2Status fmi2DoStep(fmi2Component c, fmi2Real t, fmi2Real h, fmi2Boolean)
{
    return run(c, [&](unit &u)
    {
        if(std::fabs(t - u.r->time()) > 1.0e-6*std::max(1.0, h)) {u.log(fmi2Error, "the step does not start where the last one ended"); return fmi2Error;}
        u.fresh = false;
        u.r->advance(t + h);
        return fmi2OK;
    });
}

CORAL_FMI fmi2Status fmi2CancelStep(fmi2Component) {return fmi2Error;}
CORAL_FMI fmi2Status fmi2GetStatus(fmi2Component, const fmi2StatusKind, fmi2Status*) {return fmi2Discard;}
CORAL_FMI fmi2Status fmi2GetRealStatus(fmi2Component c, const fmi2StatusKind k, fmi2Real *x)
{
    if(!c || k != fmi2LastSuccessfulTime) return fmi2Discard;
    *x = static_cast<unit*>(c)->r->time();
    return fmi2OK;
}
CORAL_FMI fmi2Status fmi2GetIntegerStatus(fmi2Component, const fmi2StatusKind, fmi2Integer*) {return fmi2Discard;}
CORAL_FMI fmi2Status fmi2GetBooleanStatus(fmi2Component, const fmi2StatusKind, fmi2Boolean*) {return fmi2Discard;}
CORAL_FMI fmi2Status fmi2GetStringStatus(fmi2Component, const fmi2StatusKind, fmi2String*) {return fmi2Discard;}
