# SPDX-License-Identifier: Apache-2.0
import os,time,subprocess,shutil,signal,re
def wait(proc,folder):
    start=time.monotonic()
    largest=0
    baseline=float(re.search(r"used\s*=\s*([0-9.]+)M",subprocess.check_output(["sysctl","-n","vm.swapusage"],text=True))[1])
    while proc.poll() is None:
        try:proc.wait(timeout=1.5);break
        except subprocess.TimeoutExpired:pass
        usage=subprocess.check_output(['ps','-A','-o','rss=,comm='],text=True)
        rss=sum(int(l.split()[0]) for l in usage.splitlines() if l.strip().endswith('openCARP'))/1024**2
        largest=max(largest,rss)
        sw=subprocess.check_output(["sysctl","-n","vm.swapusage"],text=True)
        swap=float(re.search(r"used\s*=\s*([0-9.]+)M",sw)[1])
        with open("resource.log","a") as out: print(time.strftime("%T"),folder,round(rss,2),swap,round(shutil.disk_usage(".").free/2**30,2),file=out)
        if rss>21 or swap>baseline+500 or swap>10000 or shutil.disk_usage('.').free<7.0*2**30 or time.monotonic()-start>1200:
            raise RuntimeError(f'Resource limit {folder} {rss:.2f} GiB')
    print(f'Sampled RSS sum max {largest:.1f} GiB',flush=True)
