# SPDX-License-Identifier: Apache-2.0
import os,re,time,shutil,subprocess
def swap_mib():
    return float(re.search(r'used\s*=\s*([0-9.]+)M',subprocess.check_output(['sysctl','-n','vm.swapusage'],text=True))[1])
def wait(proc,folder):
    start=time.monotonic()
    largest=0
    base=swap_mib()
    count=0
    while proc.poll() is None:
        try:proc.wait(timeout=2);break
        except subprocess.TimeoutExpired:pass
        usage=subprocess.check_output(['ps','-A','-o','rss=,comm='],text=True)
        rss=sum(int(l.split()[0]) for l in usage.splitlines() if l.strip().endswith('openCARP'))/1024**2
        largest=max(largest,rss)
        swap=swap_mib();disk=shutil.disk_usage('.').free/2**30
        free=int(re.search(r'(\d+)%',subprocess.check_output(['memory_pressure','-Q'],text=True))[1])
        count=count+1 if free<10 else 0
        with open('large_resource.log','a') as out: print(time.strftime('%T'),folder,round(rss,2),swap,round(disk,2),free,round(swap-base),file=out)
        if free<7 or count>=3 or swap>base+3800 or disk<4.5 or time.monotonic()-start>1200:
            raise RuntimeError(f'Resource limit {folder} {rss:.2f} GiB, system free {free}%, swap growth {swap-base:.1f} MiB, disk free {disk:.2f} GiB')
    print(f'Sampled RSS sum max {largest:.1f} GiB',flush=True)
