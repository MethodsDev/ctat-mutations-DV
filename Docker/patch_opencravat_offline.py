#!/usr/bin/env python3
"""
Make the installed open-cravat run without contacting the OpenCRAVAT servers.

open-cravat 3.x posts a usage record (machine specs, a MAC-derived machine id,
variant count, module list) to its metrics server at the end of every `oc run`,
and the save_metrics setting does not stop it. ctat-mutations-DV runs OpenCRAVAT
offline against a prebuilt module library, so this script:

  1. turns the two metrics POST methods into no-ops that also skip the local
     fallback file (cravat_metrics.post_job_metrics / post_opt_metrics);
     and turns off the start-of-run store query for minimum module versions
     (admin_util.check_required_updates), which can otherwise download and
     install module updates in the middle of `oc run`;
  2. writes the system config so a run never needs to rewrite it at start-up
     (save_metrics false, e-mail opt-out), points the store, publish and metrics
     URLs at a local address nothing listens on, and moves OpenCRAVAT's work,
     job, log and metrics directories under /tmp, so the installed package can
     live on a read-only filesystem.

Run once at image build time, after `pip install open-cravat`. It fails loudly if
the code it patches is not where it expects, so a version bump cannot silently
undo the patch.
"""

import importlib
import os
import re
import sys

MARK = "# ctat-mutations-DV: offline, no metrics upload"


def patch_metrics():
    import cravat.cravat_metrics as m
    path = m.__file__
    src = open(path).read()
    if MARK in src:
        print(f"[patch_opencravat_offline] already patched: {path}")
        return path
    for meth in ("post_job_metrics", "post_opt_metrics"):
        pat = re.compile(r"(\n(\s+)def " + meth + r"\(self[^)]*\):\n)")
        hits = pat.findall(src)
        if len(hits) != 1:
            sys.exit(f"[patch_opencravat_offline] expected one def {meth} in {path}, found {len(hits)}")
        indent = hits[0][1]
        src = pat.sub(lambda mo: mo.group(1) + indent + "    return False  " + MARK + "\n", src, count=1)
    open(path, "w").write(src)
    print(f"[patch_opencravat_offline] patched {path}")
    return path


OFFLINE_URL = "http://127.0.0.1:9"   # nothing listens there: any stray call fails at once, locally
RUNTIME_DIR = "/tmp/opencravat"       # writable on Terra, Docker --read-only (with a /tmp tmpfs) and Singularity


def patch_required_updates():
    import cravat.admin_util as au
    path = au.__file__
    src = open(path).read()
    if MARK in src:
        print(f"[patch_opencravat_offline] already patched: {path}")
        return
    pat = re.compile(r"(\ndef check_required_updates\(\):\n)")
    if len(pat.findall(src)) != 1:
        sys.exit(f"[patch_opencravat_offline] expected one def check_required_updates in {path}")
    src = pat.sub(lambda mo: mo.group(1) + "    return []  " + MARK + "\n", src, count=1)
    open(path, "w").write(src)
    print(f"[patch_opencravat_offline] patched {path}")


def set_system_conf():
    from cravat import admin_util as au
    from cravat import constants as c
    au.update_system_conf_file({
        c.save_metrics_key: False,
        c.user_email_key: c.default_user_email,
        c.user_email_opt_out_key: True,
        # store / publish / metrics servers: never contacted at run time
        "store_url": OFFLINE_URL,
        "publish_url": OFFLINE_URL,
        "metrics_url": OFFLINE_URL,
        # everything OpenCRAVAT writes outside the job's own output directory goes under /tmp,
        # so the installed package can sit on a read-only filesystem
        c.work_dir_key: RUNTIME_DIR + "/workspace",
        c.jobs_dir_key: RUNTIME_DIR + "/jobs",
        c.log_dir_key: RUNTIME_DIR + "/logs",
        c.metrics_dir_key: RUNTIME_DIR + "/metrics",
    })
    print("[patch_opencravat_offline] system conf updated")


def verify():
    import cravat.cravat_metrics as m
    importlib.reload(m)
    obj = m.cravatMetrics.__new__(m.cravatMetrics)
    import requests

    def boom(*a, **k):
        raise AssertionError("metrics code tried to make a network call")
    orig = requests.post
    requests.post = boom
    try:
        assert m.cravatMetrics.post_job_metrics(obj, "{}", True) is False
        assert m.cravatMetrics.post_opt_metrics(obj, "{}") is False
    finally:
        requests.post = orig
    from cravat import admin_util as au
    from cravat import constants as c
    conf = au.get_system_conf()
    assert conf.get(c.save_metrics_key) is False, conf.get(c.save_metrics_key)
    assert conf.get(c.user_email_opt_out_key) is True
    import cravat.admin_util as au2
    importlib.reload(au2)

    def no_net(*a, **k):
        raise AssertionError("check_required_updates tried to make a network call")
    orig_get = requests.get
    requests.get = no_net
    try:
        assert au2.check_required_updates() == []
    finally:
        requests.get = orig_get
    for k in ("store_url", "publish_url", "metrics_url"):
        assert conf.get(k) == OFFLINE_URL, (k, conf.get(k))
    print("[patch_opencravat_offline] verified: metrics upload disabled, system conf set")


if __name__ == "__main__":
    patch_metrics()
    patch_required_updates()
    set_system_conf()
    verify()
