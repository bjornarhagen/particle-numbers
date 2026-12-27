"""Build a corrected copy of 72 in memory. Keep the historical source intact."""
import ctypes as C
import os
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent


def replace_once(code,old,new):
    if code.count(old)!=1:
        raise ValueError(f"Expected one occurrence of {old!r}")
    return code.replace(old,new)


def source():
    code = (HERE/"ring.cpp").read_text()
    code = replace_once(code,"static double chord2(","static double legacy_chord2(")
    code = replace_once(code,"static int triangle(",'#include "chord.hpp"\n\nstatic int triangle(')
    if code.count("chord2(")!=8:
        raise ValueError("Unexpected chord call sites in ring.cpp")
    return code


def audit_source(code):
    # Keep ring available with its original signature. Append an extended
    # variant whose final argument holds two minima and disagreement counts.
    start = 'extern "C" int ring('
    if code.count(start)!=1:
        raise ValueError("Cannot find original ring entry point")
    dual = replace_once(code[code.index(start):],start,'extern "C" int audit_ring(')
    dual = replace_once(dual,"Z* velocity) {","""Z* velocity, double* audit) {
    audit[0]=audit[7]=1e100;
    audit[14]=audit[15]=0.;""")
    dual = replace_once(dual,"floor=std::min(floor,chord2(u,v));","""const double revised=chord2(u,v);
            floor=std::min(floor,revised);
            if (t>=early) {
                const double previous=legacy_chord2(u,v);
                record_chord(audit,previous,t,i,u,v);
                record_chord(audit+7,revised,t,i,u,v);
                if (std::sqrt(previous)<.7 && std::sqrt(revised)>=.7) audit[14]++;
                if (std::sqrt(revised)<.7 && std::sqrt(previous)>=.7) audit[15]++;
            }""")
    return code+"\n"+dual


def compile_source(code,library):
    subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++17","-fPIC","-shared",
                    "-ffp-contract=off","-I",str(HERE),"-x","c++","-","-o",str(library)],
                   input=code,text=True,check=True)
    return C.CDLL(str(library))


def compile_ring(audit=False):
    code = source()
    lib = compile_source(audit_source(code) if audit else code,HERE/"chords.so")
    i,d,p = C.c_int,C.c_double,C.c_void_p
    args = [i,d,d,d,i,i,i,i,p,p,p,p,p,p]
    lib.ring.argtypes,lib.ring.restype = args,i
    lib.distances.argtypes,lib.distances.restype = [i,p,p],None
    if audit:
        lib.audit_ring.argtypes,lib.audit_ring.restype = args+[p],i
    return lib
