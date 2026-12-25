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

#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<atomic>
#include<condition_variable>
#include<mutex>
#include<thread>
#include<vector>

namespace coral
{

namespace
{
    class pool
    {
    public:
        ~pool() {resize(1);}
        int size() const {return (int)t_.size() + 1;}
        void resize(int n)
        {
            {
                std::lock_guard<std::mutex> l(m_);
                stop_ = true;
            }
            go_.notify_all();
            for(auto &t : t_) t.join();
            t_.clear();
            stop_ = false;
            const long now = job_;
            for(int k=1; k<n; ++k) t_.emplace_back([this, now]() {work(now);});
        }
        void run(int n, const std::function<void(int)> &f)
        {
            {
                std::lock_guard<std::mutex> l(m_);
                f_ = &f;
                n_ = n;
                next_ = 0;
                busy_ = (int)t_.size();
                ++job_;
            }
            go_.notify_all();
            for(int i; (i = next_++) < n; ) f(i);
            // the others are about to end: a short wait without sleeping
            for(int k=0; k<2000 && busy_.load() > 0; ++k) std::this_thread::yield();
            std::unique_lock<std::mutex> l(m_);
            done_.wait(l, [this]() {return busy_.load() == 0;});
        }

    private:
        void work(long seen)
        {
            for(;;)
            {
                // the next job of the same step comes soon
                for(int k=0; k<2000 && job_.load() == seen && !stop_.load(); ++k) std::this_thread::yield();
                {
                    std::unique_lock<std::mutex> l(m_);
                    go_.wait(l, [&]() {return stop_.load() || job_.load() != seen;});
                    if(stop_) return;
                    seen = job_;
                }
                for(int i; (i = next_++) < n_; ) (*f_)(i);
                if(--busy_ == 0)
                {
                    std::lock_guard<std::mutex> l(m_);
                    done_.notify_one();
                }
            }
        }
        std::vector<std::thread> t_;
        std::mutex m_;
        std::condition_variable go_, done_;
        std::atomic<bool> stop_{false};
        std::atomic<long> job_{0};
        std::atomic<int> next_{0}, busy_{0};
        const std::function<void(int)> *f_ = nullptr;
        int n_ = 0;
    };
    pool &the_pool()
    {
        static pool p;
        return p;
    }
    int count = 1;
}

void set_threads(int n)
{
    n = std::clamp(n, 1, 64);
    if(n == count) return;
    count = n;
    the_pool().resize(n);
}

int threads() {return count;}

void parallel_for(int n, const std::function<void(int)> &f)
{
    if(count < 2 || n < 2)
        for(int i=0; i<n; ++i) f(i);
    else
        the_pool().run(n, f);
}

}
