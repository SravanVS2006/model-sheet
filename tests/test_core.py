import copy, sys
from modelsheet.core import *
R=[]
def t(name, fn):
    try: fn(); R.append((name,True,""))
    except Exception as e: R.append((name,False,f"{type(e).__name__}: {str(e)[:150]}"))
def raises(fn, frag=None):
    try: fn()
    except SheetError as e:
        assert frag is None or frag in str(e), f"message lacks '{frag}': {e}"; return
    raise AssertionError("no SheetError raised")
E_=EXAMPLE_SHEET
def mod(f):
    s=copy.deepcopy(E_); f(s); return s
# formulas
t("eval basic", lambda: [parse_expression("2+3*4").evaluate({})==14 or 1/0])
t("power right-assoc & ^", lambda: parse_expression("2^3^2").evaluate({})==512 or 1/0)
t("unary minus", lambda: parse_expression("-x^2").evaluate({"x":3})==-9 or 1/0)
t("functions", lambda: abs(parse_expression("max(1,exp(0))+tanh(0)+log(1)").evaluate({})-1)<1e-12 or 1/0)
t("names found", lambda: parse_expression("k*A^2/(K+B)").names=={"k","A","B","K"} or 1/0)
for bad in ["__import__('os')","a.b","a[0]","lambda: 1","a if b else c","a<b","f(x)","exp(1,2)","sqrt(4)","x=1","'str'","True","1 and 2","(1,2)"]:
    t("reject "+bad, lambda b=bad: raises(lambda: parse_expression(b)))
t("function as variable", lambda: raises(lambda: parse_expression("exp+1"),"function name"))
t("unknown name msg", lambda: raises(lambda: parse_expression("a+b").evaluate({"a":1}),"unknown name 'b'"))
t("complex result", lambda: raises(lambda: parse_expression("(-8)^0.5").evaluate({}),"complex"))
t("div zero", lambda: raises(lambda: parse_expression("1/0").evaluate({}),"cannot be evaluated"))
t("to_text roundtrip", lambda: parse_expression(parse_expression("-a^2+b*3").to_text({"a":"A_m"})).evaluate({"A_m":3,"b":2})==-3 or 1/0)
t("empty / long", lambda: (raises(lambda: parse_expression("  ")), raises(lambda: parse_expression("1+"*1100+"1"))))
# lint
t("example is clean", lambda: [p for p in lint_sheet(E_) if p.level=="error"]==[] or 1/0)
t("normalize example", lambda: normalize(E_))
def lintcodes(s): return {p.code for p in lint_sheet(s) if p.level=="error"}
t("missing value listed with units", lambda: ("VALUES_MISSING" in lintcodes(mod(lambda s: s["parameters"]["kt"].update(value=None)))) or 1/0)
t("demo mode fills + watermark", lambda: (lambda n: n["watermark"] and n["mode"]=="demo")(normalize(mod(lambda s:(s["parameters"]["kt"].update(value=None), s["meta"].update(mode="demo"), s.update(demo_values={"kt":0.05}))))) or 1/0)
t("wrong k units order", lambda: "UNITS_MISMATCH" in lintcodes(mod(lambda s: s["parameters"]["kcat"].update(units="1/s"))) or 1/0)
t("wrong time unit", lambda: "UNITS_MISMATCH" in lintcodes(mod(lambda s: s["parameters"]["kt"].update(units="1/min"))) or 1/0)
t("wrong conc unit", lambda: "UNITS_MISMATCH" in lintcodes(mod(lambda s: s["parameters"]["kcat"].update(units="1/(nM*s)"))) or 1/0)
t("unreadable units = warning only", lambda: (lambda s: ("UNITS_UNREADABLE" in {p.code for p in lint_sheet(s)}) and not lintcodes(s))(mod(lambda s: s["parameters"]["kt"].update(units="per second"))) or 1/0)
t("species time rejected", lambda: "SPECIES_TIME" in lintcodes(mod(lambda s: s["species"][1].update(id="time"))) or 1/0)
t("unknown species", lambda: "UNKNOWN_SPECIES" in lintcodes(mod(lambda s: s["reactions"][0].update(inputs=["Zzz","Enz"]))) or 1/0)
t("duplicate reaction", lambda: "REACTION_DUPLICATE" in lintcodes(mod(lambda s: s["reactions"].append({"id":"dup","kind":"massaction","inputs":["Sub","Enz"],"outputs":["X","Enz"],"k":"kcat"}))) or 1/0)
t("variant unset stops", lambda: "VARIANT_UNSET" in lintcodes(mod(lambda s: s.update(variants={"v":{"options":["a","b"],"selected":None}}))) or 1/0)
t("missing ic", lambda: "IC_MISSING" in lintcodes(mod(lambda s: s["species"][0].pop("ic"))) or 1/0)
t("bad formula in rate", lambda: "RATE_FORMULA" in lintcodes(mod(lambda s: s["reactions"].append({"id":"g","kind":"general","inputs":[],"outputs":["R"],"rate":"__import__('os')"}))) or 1/0)
t("malformed sheet gives message", lambda: "SHEET_SHAPE" in lintcodes({"meta":5}) or 1/0)
t("check_sheet lists all errors", lambda: raises(lambda: check_sheet(mod(lambda s:(s["parameters"]["kt"].update(value=None), s["species"][0].pop("ic")))),"IC_MISSING"))
# normalize behaviour
N=normalize(E_); byid={r["id"]:r for r in N["reactions"]}
t("transport ratio", lambda: abs(byid["move_X_in"]["transport"]["ratio"]-10.0)<1e-12 or 1/0)
t("transport expr uses ratio", lambda: "10.0" in byid["move_X_in"]["expr"] or 1/0)
t("clamped Enz removed, rate kept", lambda: byid["make_X"]["kind"]=="general" and byid["make_X"]["inputs"]==["Sub"] and byid["make_X"]["outputs"]==["X"] and "Enz" in byid["make_X"]["expr"] or 1/0)
t("hill expanded", lambda: byid["make_R"]["kind"]=="general" and "Xs" in byid["make_R"]["expr"] or 1/0)
t("sink expanded per species", lambda: "Xs_sink_Xs" in byid and "R_sink_R" in byid or 1/0)
t("variant filters", lambda: (lambda n: "x_off" not in {r["id"] for r in n["reactions"]})(normalize(mod(lambda s:(s.update(variants={"v":{"options":["a","b"],"selected":"a"}}), s["reactions"].append({"id":"x_off","kind":"sink","species":["R"],"k":"kdR","when":{"variant":"v","is":"b"}}))))) or 1/0)
t("reversible splits", lambda: (lambda n: {"b_fwd","b_rev"}<= {r["id"] for r in n["reactions"]})(normalize(mod(lambda s: s["reactions"].append({"id":"b","kind":"massaction","inputs":["Xs","R"],"outputs":["Sub"],"k":"kcat","k_reverse":"kdR"})))) or 1/0)
t("clamped-only reaction dropped", lambda: (lambda n: any("dropped" in x for x in n["notes"]))(normalize(mod(lambda s: s["reactions"].append({"id":"c","kind":"sink","species":["Enz"],"k":"kdR"})))) or 1/0)
t("ic formula", lambda: normalize(mod(lambda s: s["species"][1].update(ic="2*kt")))["species"][1]["ic"]==0.1 or 1/0)
t("same sheet unchanged by normalize", lambda: (lambda c: (normalize(c), c==E_)[1])(copy.deepcopy(E_)) or 1/0)
p=sum(1 for _,ok,_ in R if ok); f=[(n,m) for n,ok,m in R if not ok]
print(f"test_sheet_core: {p} passed, {len(f)} failed"); [print("  FAIL",n,m) for n,m in f]; sys.exit(1 if f else 0)
