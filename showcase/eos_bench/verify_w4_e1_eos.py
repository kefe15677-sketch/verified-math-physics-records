#!/usr/bin/env python3
"""
Standalone Zero-Import Verifier for W4-E1 EOS-Bench Multi-Satellite Scheduling.
Author: Lilo Faafiti
Credit: "Because of God, I could do this — because I don't even know algebra."
Status: UNTESTED IDEA

Uses ONLY Python standard library. Independently parses raw EOS-Bench scenario JSON
and verifies every constraint in EOS-Bench ConstraintModel (post-75f8c0f).
"""
import argparse
import json
import math
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

AGILITY_PROFILES = {
    "High-Agility": (3.00, 4.00, 5.00, 6.00),
    "Standard-Agility": (1.50, 2.00, 2.50, 3.00),
    "Low-Agility": (0.75, 1.00, 1.25, 1.50),
    "Limited-Agility": (0.50, 0.67, 0.83, 1.00),
}
A1, A2, A3, A4 = 5.0, 10.0, 16.0, 22.0
C_SMALL = 11.66


def parse_iso(s: str) -> datetime:
    s = (s or "").strip()
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is not None:
        dt = dt.astimezone(timezone.utc).replace(tzinfo=None)
    return dt


def infer_maneuverability(sat: dict) -> str:
    def _norm(v):
        if isinstance(v, str):
            low = v.strip().lower()
            if "non" in low:
                return "non_agile"
            if "agile" in low:
                return "agile"
        return None
    mcap = sat.get("maneuverability_capability")
    if isinstance(mcap, dict):
        v = _norm(mcap.get("maneuverability_type") or mcap.get("type"))
        if v:
            return v
    for k in ("maneuverability_type",):
        v = _norm(sat.get(k))
        if v:
            return v
    return "agile"


def compute_transition_agile(dg: float, profile: str = "Standard-Agility") -> float:
    if dg <= 10.0:
        return C_SMALL
    v1, v2, v3, v4 = AGILITY_PROFILES.get(profile, AGILITY_PROFILES["Standard-Agility"])
    if dg <= 30.0:
        return A1 + dg / v1
    if dg <= 60.0:
        return A2 + dg / v2
    if dg <= 90.0:
        return A3 + dg / v3
    return A4 + dg / v4


def extract_att(angles, want_first: bool):
    if angles is None:
        return None
    if isinstance(angles, dict):
        for ks in (("roll", "pitch", "yaw"), ("gamma", "pi", "psi"), ("roll_angles", "pitch_angles", "yaw_angles")):
            if all(k in angles for k in ks):
                rl, pl, yl = angles[ks[0]], angles[ks[1]], angles[ks[2]]
                if isinstance(rl, list) and rl:
                    idx = 0 if want_first else -1
                    return (float(rl[idx]), float(pl[idx]), float(yl[idx]))
        if all(k in angles for k in ("roll_angle", "pitch_angle", "yaw_angle")):
            return (float(angles["roll_angle"]), float(angles["pitch_angle"]), float(angles["yaw_angle"]))
    if isinstance(angles, list) and angles:
        rec = angles[0] if want_first else angles[-1]
        if isinstance(rec, dict) and all(k in rec for k in ("roll", "pitch", "yaw")):
            return (float(rec["roll"]), float(rec["pitch"]), float(rec["yaw"]))
        if isinstance(rec, (list, tuple)) and len(rec) >= 3:
            return (float(rec[0]), float(rec[1]), float(rec[2]))
    return None


def verify_schedule(scenario_path: str, schedule_path: str, agility_profile: str = "Standard-Agility", non_agile_transition_s: float = 10.0) -> dict:
    with open(scenario_path, "r", encoding="utf-8") as f:
        scen = json.load(f)
    with open(schedule_path, "r", encoding="utf-8") as f:
        sched = json.load(f)

    meta = scen.get("metadata", {})
    global_step = float(meta.get("time_step", 1.0) or 1.0)

    # Parse satellites
    sats = {}
    for s in scen.get("satellites", []):
        sid = s["id"]
        specs = s.get("satellite_specs") or {}
        sensors = {}
        obs_cap = s.get("observation_capability") or {}
        for sen in obs_cap.get("sensors") or []:
            if sen.get("sensor_id"):
                sensors[sen["sensor_id"]] = {
                    "data_rate_Mbps": float(sen.get("data_rate_Mbps", 0.0) or 0.0),
                    "power_consumption_W": float(sen.get("power_consumption_W", 0.0) or 0.0),
                }
        sats[sid] = {
            "type": infer_maneuverability(s),
            "max_storage_GB": float(specs.get("max_data_storage_GB", 0.0) or 0.0),
            "max_power_W": float(specs.get("max_power_W", 0.0) or 0.0),
            "sensors": sensors,
        }

    # Parse missions
    missions = {}
    for m in scen.get("missions", []):
        mid = m["id"]
        req = m.get("observation_requirement") or {}
        missions[mid] = {
            "priority": float(m.get("priority", 0.0)),
            "duration_s": float(req.get("duration_s", 0.0)),
        }

    # Parse raw observation windows indexed by (satellite_id, mission_id)
    win_index = {}
    for ow in scen.get("observation_windows", []):
        sat_id = ow["satellite_id"]
        mid = ow["mission_id"]
        sensor_id = ow.get("sensor_id", "")
        for tw in ow.get("time_windows", []):
            ws = parse_iso(tw["start_time"])
            we = parse_iso(tw["end_time"])
            step = float(tw.get("time_step", global_step) or global_step)
            orbit = int(tw.get("orbit_number", 0) or 0)
            win_index.setdefault((sat_id, mid), []).append({
                "ws": ws,
                "we": we,
                "step": step,
                "orbit": orbit,
                "sensor_id": sensor_id,
                "agile_data": tw.get("agile_data"),
                "non_agile_data": tw.get("non_agile_data"),
            })

    has_gs = bool(scen.get("ground_stations"))
    assigns = sched.get("assignments", [])
    errors = []
    seen_tasks = set()
    by_sat = {}
    orbit_res = {}  # (sat_id, orbit) -> [storage_GB, power_W]

    for idx, a in enumerate(assigns):
        tid = a.get("task_id")
        sid = a.get("satellite_id")
        if tid not in missions:
            errors.append(f"[{idx}] unknown task_id {tid}")
            continue
        if tid in seen_tasks:
            errors.append(f"[{idx}] duplicate task_id {tid}")
            continue
        seen_tasks.add(tid)

        if sid not in sats:
            errors.append(f"[{idx}] unknown satellite_id {sid}")
            continue

        st = parse_iso(a["sat_start_time"])
        et = parse_iso(a["sat_end_time"])
        dur = (et - st).total_seconds()
        req_dur = missions[tid]["duration_s"]
        if dur + 1e-6 < req_dur:
            errors.append(f"[{idx}] task {tid} duration {dur:.3f}s < required {req_dur:.3f}s")

        # Match against raw published visibility window
        cands = win_index.get((sid, tid), [])
        matched_w = None
        for w in cands:
            if st >= w["ws"] - timedelta(milliseconds=1) and et <= w["we"] + timedelta(milliseconds=1):
                matched_w = w
                break
        if matched_w is None:
            errors.append(f"[{idx}] task {tid} on {sid} [{a['sat_start_time']}, {a['sat_end_time']}] not inside any published visibility window")
            continue

        # Re-derive exact angles from raw scenario window
        sat_info = sats[sid]
        step = matched_w["step"]
        k = int(round((st - matched_w["ws"]).total_seconds() / step))
        n_frames = max(1, int(math.ceil((dur / step) - 1e-9)))
        raw_angles = None
        if sat_info["type"] == "non_agile":
            raw_angles = matched_w["non_agile_data"]
        else:
            ad = matched_w["agile_data"]
            if isinstance(ad, dict) and all(kk in ad for kk in ("roll_angles", "pitch_angles", "yaw_angles")):
                rl = ad["roll_angles"]
                pl = ad["pitch_angles"]
                yl = ad["yaw_angles"]
                if k < 0 or k >= len(rl):
                    errors.append(f"[{idx}] task {tid} angle slice start k={k} out of range [0, {len(rl)})")
                else:
                    raw_angles = {
                        "roll_angles": rl[k:k + n_frames],
                        "pitch_angles": pl[k:k + n_frames],
                        "yaw_angles": yl[k:k + n_frames],
                    }

        # Check provided sat_angles against raw_angles if provided
        if a.get("sat_angles") is not None and raw_angles is not None:
            p_first = extract_att(a["sat_angles"], True)
            r_first = extract_att(raw_angles, True)
            p_last = extract_att(a["sat_angles"], False)
            r_last = extract_att(raw_angles, False)
            if p_first and r_first and sum(abs(x - y) for x, y in zip(p_first, r_first)) > 1e-3:
                errors.append(f"[{idx}] task {tid} sat_angles first frame mismatch vs raw scenario")
            if p_last and r_last and sum(abs(x - y) for x, y in zip(p_last, r_last)) > 1e-3:
                errors.append(f"[{idx}] task {tid} sat_angles last frame mismatch vs raw scenario")

        use_angles = raw_angles if raw_angles is not None else a.get("sat_angles")

        # Recompute per-orbit storage & power from raw satellite specs
        sensor_id = a.get("sensor_id") or matched_w["sensor_id"]
        spec = sat_info["sensors"].get(sensor_id)
        if spec is None and sat_info["sensors"]:
            spec = next(iter(sat_info["sensors"].values()))
        data_gb = (spec["data_rate_Mbps"] * dur) / (8.0 * 1024.0) if spec else 0.0
        pow_w = spec["power_consumption_W"] if spec else 0.0
        orbit = matched_w["orbit"]
        key = (sid, orbit)
        if key not in orbit_res:
            orbit_res[key] = [0.0, 0.0]
        orbit_res[key][0] += data_gb
        orbit_res[key][1] += pow_w

        if has_gs:
            if not a.get("ground_station_id") or not a.get("gs_start_time") or not a.get("gs_end_time"):
                errors.append(f"[{idx}] task {tid} missing ground station downlink")
            else:
                gs_s = parse_iso(a["gs_start_time"])
                if gs_s < et:
                    errors.append(f"[{idx}] task {tid} downlink starts before observation ends")

        by_sat.setdefault(sid, []).append((st, et, tid, use_angles))

    # Check per-orbit resource limits
    for (sid, orbit), (stor, pwr) in orbit_res.items():
        sinfo = sats[sid]
        if sinfo["max_storage_GB"] > 0 and stor - sinfo["max_storage_GB"] > 1e-9:
            errors.append(f"sat {sid} orbit {orbit} storage {stor:.4f} GB > max {sinfo['max_storage_GB']:.4f} GB")
        if sinfo["max_power_W"] > 0 and pwr - sinfo["max_power_W"] > 1e-9:
            errors.append(f"sat {sid} orbit {orbit} power {pwr:.2f} W > max {sinfo['max_power_W']:.2f} W")

    # Check satellite non-overlap + exact agile/non-agile transition times (all pairs & adjacent)
    for sid, items in by_sat.items():
        items.sort(key=lambda x: (x[0], x[1]))
        sinfo = sats[sid]
        n = len(items)
        for i in range(n):
            st_i, et_i, tid_i, ang_i = items[i]
            # Check all subsequent tasks (EOS-Bench checks pairwise on same sat!)
            for j in range(i + 1, n):
                st_j, et_j, tid_j, ang_j = items[j]
                if et_i > st_j:
                    errors.append(f"sat {sid} overlap: {tid_i} ends {et_i.isoformat()} > {tid_j} starts {st_j.isoformat()}")
                    continue
                if sinfo["type"] == "non_agile":
                    trans_s = non_agile_transition_s
                else:
                    att1 = extract_att(ang_i, False)
                    att2 = extract_att(ang_j, True)
                    if att1 is None or att2 is None:
                        trans_s = C_SMALL
                    else:
                        dg = abs(att2[0] - att1[0]) + abs(att2[1] - att1[1]) + abs(att2[2] - att1[2])
                        trans_s = compute_transition_agile(dg, agility_profile)
                gap_s = (st_j - et_i).total_seconds()
                if gap_s + 1e-9 < trans_s:
                    errors.append(f"sat {sid} transition violation {tid_i}->{tid_j}: gap={gap_s:.3f}s < required {trans_s:.3f}s")
                # Once gap > max possible transition (~150s), no need to check far-future pairs for transition
                if gap_s > 200.0:
                    break

    tp = sum(missions[tid]["priority"] for tid in seen_tasks)
    tcr = len(seen_tasks) / float(len(missions)) if missions else 0.0
    reported_tp = None
    if isinstance(sched.get("metrics"), dict):
        reported_tp = sched["metrics"].get("TP")
        if reported_tp is not None and abs(float(reported_tp) - tp) > 1e-6:
            errors.append(f"reported TP {reported_tp} != recomputed TP {tp}")

    return {
        "scenario": Path(scenario_path).name,
        "schedule": Path(schedule_path).name,
        "passed": len(errors) == 0,
        "assigned_tasks": len(seen_tasks),
        "total_tasks": len(missions),
        "TP": tp,
        "TCR": round(tcr, 6),
        "error_count": len(errors),
        "errors": errors[:20],
    }


def main():
    ap = argparse.ArgumentParser(description="Standalone zero-import EOS-Bench verifier")
    ap.add_argument("scenario", help="Path to raw scenario JSON")
    ap.add_argument("schedule", help="Path to schedule JSON")
    ap.add_argument("--agility", default="Standard-Agility")
    args = ap.parse_args()
    res = verify_schedule(args.scenario, args.schedule, agility_profile=args.agility)
    print(json.dumps(res, indent=2))
    sys.exit(0 if res["passed"] else 1)


if __name__ == "__main__":
    main()
