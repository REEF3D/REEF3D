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
// REEF3D::CORAL: one line of the input file (coral_input.h): its words, and the values that follow its keys. Errors carry
// the line number. A word that no reader asked for ends the run (finish).

#ifndef CORAL_INPUT_ITEM_H_
#define CORAL_INPUT_ITEM_H_

#include"coral/core/coral_types.h"
#include<cstdlib>
#include<memory>
#include<set>
#include<stdexcept>
#include<string>
#include<vector>

namespace coral
{
    // one input line: keyword, then words and key-value pairs
    struct input_item
    {
        int line = 0;
        std::vector<std::string> t;
        int first = 1;      // first word searched for keys: 2 after the name of a named item (a name may be a key)
        // the keys this line was asked for and the words read from it (common to the copies of an item): what is left at the
        // end is a word the reader does not know, see finish()
        std::shared_ptr<std::set<std::string>> asked = std::make_shared<std::set<std::string>>();
        std::shared_ptr<std::set<int>> taken = std::make_shared<std::set<int>>();

        [[noreturn]] void fail(const std::string &msg) const
        {
            throw std::runtime_error("CORAL input, line " + std::to_string(line) + " (" + t[0] + "): " + msg);
        }
        int find(const std::string &key, int from=-1) const
        {
            asked->insert(key);
            for(int i=(from < 0 ? first : from); i<(int)t.size(); ++i)
                if(t[i]==key)
                    return i;
            return -1;
        }
        bool has(const std::string &key) const {return find(key) >= 0;}
        double num(int i) const
        {
            if(i >= (int)t.size()) fail("value missing at the end of the line");
            try {size_t n; const double v = std::stod(t[i], &n); if(n != t[i].size()) throw 0; return v;}
            catch(...) {fail("'" + t[i] + "' is not a number");}
        }
        double get(const std::string &key, double def) const
        {
            const int i = find(key);
            return i < 0 ? def : num(i+1);
        }
        double need(const std::string &key) const
        {
            const int i = find(key);
            if(i < 0) fail("'" + key + "' is required");
            return num(i+1);
        }
        Vec3 vec(int i) const {return Vec3(num(i), num(i+1), num(i+2));}
        Vec3 vec(const std::string &key, const Vec3 &def) const
        {
            const int i = find(key);
            return i < 0 ? def : vec(i+1);
        }
        Vec3 need_vec(const std::string &key) const
        {
            const int i = find(key);
            if(i < 0) fail("'" + key + "' is required");
            return vec(i+1);
        }
        std::string word(int i) const
        {
            if(i >= (int)t.size()) fail("word missing at the end of the line");
            taken->insert(i);
            return t[i];
        }
        // word i is this one (false beyond the end of the line)
        bool is(int i, const char *w) const
        {
            if(i >= (int)t.size() || t[i] != w) return false;
            taken->insert(i);
            return true;
        }
        std::string word(const std::string &key) const
        {
            const int i = find(key);
            if(i < 0) fail("'" + key + "' is required");
            return word(i+1);
        }
        // a line not read to its end (check mode)
        void skip() const {for(int i=0; i<(int)t.size(); ++i) taken->insert(i);}
        // a word nobody asked for (misspelt, of a newer version, without effect with the others) ends the run instead of being
        // passed over. Called at the end of the reading and, on the lines that solve a flow while read, before that work:
        // 'later' are then the keys asked for after it, 'later_word' those followed by a word (a file)
        void finish(const std::vector<std::string> &later = {}, const std::vector<std::string> &later_word = {}) const
        {
            for(const std::string &k : later) asked->insert(k);
            for(const std::string &k : later_word)
                for(int i=find(k); i>=0; i=find(k, i+1)) taken->insert(i+1);
            for(int i=first; i<(int)t.size(); ++i)
            {
                char *e;
                std::strtod(t[i].c_str(), &e);
                if(*e == 0 || asked->count(t[i]) || taken->count(i)) continue;
                fail("'" + t[i] + "' is not known here (misspelt, not in this version of CORAL, or without effect with the other words of the line)");
            }
        }
    };
}

#endif
