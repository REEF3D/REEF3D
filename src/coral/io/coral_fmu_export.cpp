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
#include"coral/io/coral_fmu_export.h"
#include"coral/core/coral_version.h"
#include"coral/io/coral_runner.h"
#include<cstdint>
#include<cstdio>
#include<cstdlib>
#include<fstream>
#include<iterator>
#include<ostream>
#include<set>
#include<sstream>
#include<stdexcept>
#include<sys/stat.h>
#include<vector>

namespace coral
{

namespace
{
    std::string read_all(const std::string &f)
    {
        std::ifstream s(f, std::ios::binary);
        if(!s) throw std::runtime_error("fmu: cannot read " + f);
        return std::string(std::istreambuf_iterator<char>(s), std::istreambuf_iterator<char>());
    }

    std::uint32_t crc32(const std::string &d)
    {
        static const std::vector<std::uint32_t> table = []
        {
            std::vector<std::uint32_t> t(256);
            for(std::uint32_t i=0; i<256; ++i)
            {
                std::uint32_t c = i;
                for(int k=0; k<8; ++k) c = c & 1u ? 0xedb88320u ^ (c >> 1) : c >> 1;
                t[i] = c;
            }
            return t;
        }();
        std::uint32_t c = 0xffffffffu;
        for(unsigned char b : d) c = table[(c ^ b) & 0xffu] ^ (c >> 8);
        return c ^ 0xffffffffu;
    }

    // a zip archive with stored files
    class zip
    {
    public:
        void add(const std::string &name, const std::string &data)
        {
            const std::uint32_t crc = crc32(data), n = (std::uint32_t)data.size(), at = (std::uint32_t)body_.size();
            std::string h;
            put(h, 0x04034b50u, 4);
            common(h, crc, n, name);
            put(h, 0, 2);
            body_ += h + name + data;
            put(dir_, 0x02014b50u, 4);
            put(dir_, 0x0314u, 2);                       // made on unix: with the file mode
            common(dir_, crc, n, name);
            put(dir_, 0, 2);
            put(dir_, 0, 2);
            put(dir_, 0, 2);
            put(dir_, 0, 2);
            put(dir_, (std::uint32_t)(0100755u << 16), 4);
            put(dir_, at, 4);
            dir_ += name;
            ++n_;
        }
        std::string finish() const
        {
            std::string e;
            put(e, 0x06054b50u, 4);
            put(e, 0, 4);
            put(e, n_, 2);
            put(e, n_, 2);
            put(e, (std::uint32_t)dir_.size(), 4);
            put(e, (std::uint32_t)body_.size(), 4);
            put(e, 0, 2);
            return body_ + dir_ + e;
        }

    private:
        static void put(std::string &s, std::uint32_t v, int bytes) {for(int i=0; i<bytes; ++i) s.push_back((char)((v >> (8*i)) & 0xffu));}
        // version, flags, method, time, date (1 Jan 2026), crc, sizes, length of the name
        static void common(std::string &s, std::uint32_t crc, std::uint32_t n, const std::string &name)
        {
            put(s, 20, 2);
            put(s, 0, 2);
            put(s, 0, 2);
            put(s, 0, 2);
            put(s, ((2026 - 1980) << 9) | (1 << 5) | 1, 2);
            put(s, crc, 4);
            put(s, n, 4);
            put(s, n, 4);
            put(s, (std::uint32_t)name.size(), 2);
        }
        std::string body_, dir_;
        std::uint32_t n_ = 0;
    };

    std::string xml(const std::string &s)
    {
        std::string r;
        for(char c : s)
        {
            if(c=='&') r += "&amp;";
            else if(c=='<') r += "&lt;";
            else if(c=='>') r += "&gt;";
            else if(c=='"') r += "&quot;";
            else r.push_back(c);
        }
        return r;
    }

    std::string number(double x)
    {
        char b[40];
        std::snprintf(b, sizeof(b), "%.17g", x);
        return b;
    }
}

std::string fmu_guid(const std::string &input)
{
    char b[64];
    std::snprintf(b, sizeof(b), "{%08x-c02a-4f3d-9000-%012llx}", crc32(read_all(input)), (unsigned long long)crc32(std::string(banner())));
    return b;
}

void write_fmu(const std::string &input, const std::string &fmu, const std::string &executable, std::ostream &log)
{
    const case_runner r(input);
#ifdef __APPLE__
    const std::string platform = "darwin64", ext = ".dylib";
#else
    const std::string platform = "linux64", ext = ".so";
#endif
    std::string lib;
    if(const char *e = std::getenv("CORAL_FMU_LIB")) lib = e;
    else
    {
        const size_t k = executable.find_last_of('/');
        lib = (k == std::string::npos ? std::string(".") : executable.substr(0, k)) + "/libcoral_fmu" + ext;
    }
    if(!std::ifstream(lib)) throw std::runtime_error("fmu: the library " + lib + " is not there: make coral_fmu, or its path in CORAL_FMU_LIB");

    // the variables: the independent one, inputs, outputs
    std::ostringstream x, s;
    size_t k = fmu.find_last_of('/');
    std::string name = k == std::string::npos ? fmu : fmu.substr(k+1);
    if(name.size() > 4 && name.substr(name.size()-4) == ".fmu") name = name.substr(0, name.size()-4);
    x<<"<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<fmiModelDescription fmiVersion=\"2.0\" modelName=\""<<xml(name)<<"\" guid=\""<<fmu_guid(input)
     <<"\" generationTool=\""<<xml(banner())<<"\" variableNamingConvention=\"flat\" numberOfEventIndicators=\"0\">\n"
     <<"  <CoSimulation modelIdentifier=\"coral\" canHandleVariableCommunicationStepSize=\"true\" canInterpolateInputs=\"false\" "
       "maxOutputDerivativeOrder=\"0\" canGetAndSetFMUstate=\"true\" canSerializeFMUstate=\"true\"/>\n"
     <<"  <DefaultExperiment startTime=\""<<number(r.c.run.t_start)<<"\" stopTime=\""<<number(r.c.run.t_end)<<"\" stepSize=\""<<number(r.c.run.dt)<<"\"/>\n"
     <<"  <ModelVariables>\n"
     <<"    <ScalarVariable name=\"time\" valueReference=\"999999\" causality=\"independent\" variability=\"continuous\"><Real unit=\"s\"/></ScalarVariable>\n";
    int index = 1;
    std::set<std::string> units{"s"}, names{"time"};
    std::ostringstream out;
    for(size_t i=0; i<r.c.inputs.size(); ++i)
    {
        const live_input &q = r.c.inputs[i];
        if(!names.insert(q.name).second) throw std::runtime_error("fmu: input " + q.name + ": the name is taken");
        units.insert(q.unit);
        x<<"    <ScalarVariable name=\""<<xml(q.name)<<"\" valueReference=\""<<i<<"\" causality=\"input\" variability=\"continuous\" description=\""
         <<xml(q.what)<<"\"><Real unit=\""<<xml(q.unit)<<"\" start=\""<<number(q.value)<<"\"/></ScalarVariable>\n";
        ++index;
    }
    const std::vector<int> sel = r.selected();
    for(size_t i=0; i<sel.size(); ++i)
    {
        std::string n = r.names()[sel[i]];
        if(!names.insert(n).second) throw std::runtime_error("fmu: the channel " + n + " has the name of an input or another channel");
        x<<"    <ScalarVariable name=\""<<xml(n)<<"\" valueReference=\""<<fmu_first_output + i<<"\" causality=\"output\" variability=\"continuous\"><Real/></ScalarVariable>\n";
        out<<"      <Unknown index=\""<<++index<<"\"/>\n";
    }
    x<<"  </ModelVariables>\n  <ModelStructure>\n    <Outputs>\n"<<out.str()<<"    </Outputs>\n    <InitialUnknowns>\n"<<out.str()
     <<"    </InitialUnknowns>\n  </ModelStructure>\n</fmiModelDescription>\n";
    std::string md = x.str();
    std::string u = "  <UnitDefinitions>\n";
    for(const std::string &q : units) u += "    <Unit name=\"" + xml(q) + "\"/>\n";
    u += "  </UnitDefinitions>\n";
    md.insert(md.find("  <DefaultExperiment"), u);

    zip z;
    z.add("modelDescription.xml", md);
    z.add("binaries/" + platform + "/coral" + ext, read_all(lib));
    const std::string text = read_all(input);
    z.add("resources/coral.txt", text);
    k = input.find_last_of('/');
    const std::string dir = k == std::string::npos ? "" : input.substr(0, k+1);
    std::set<std::string> files{"coral.txt"};
    for(const auto &l : coral_case::split(text))
        for(size_t i=1; i<l.second.size(); ++i)
        {
            const std::string &w = l.second[i];
            struct stat st;
            if(files.count(w) || w[0]=='/' || stat((dir + w).c_str(), &st) != 0 || !S_ISREG(st.st_mode)) continue;
            if(w.find("..") != std::string::npos) throw std::runtime_error("fmu: " + w + " lies above the folder of the input file; the files of an FMU are in it");
            files.insert(w);
            z.add("resources/" + w, read_all(dir + w));
        }
    std::ofstream f(fmu, std::ios::binary);
    if(!f) throw std::runtime_error("fmu: cannot write " + fmu);
    const std::string a = z.finish();
    f.write(a.data(), (std::streamsize)a.size());
    log<<"fmu: "<<fmu<<", "<<r.c.inputs.size()<<" inputs, "<<sel.size()<<" outputs, "<<files.size()<<" files, "<<platform<<std::endl;
}

}
