#!/usr/bin/env python3

"""
ctat_genome_lib_manager.py

Keeps an installed CTAT genome lib (ctat_genome_lib_build_dir) up to date and adds the optional
supplements, using the releases listed in the CTAT resource catalog
(https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/ctat_resource_catalog.json).

  status               what is installed, and what newer releases are available
  upgrade-fusion-lib   install the latest (or a given) CTAT human fusion annotation lib
  install-mutation-lib install the CTAT mutation lib supplement (for ctat-mutations-DV)
  install-vif-lib      install the virus insertion finding supplement (for CTAT-VirusIntegrationFinder)

Every change is recorded in <genome_lib_dir>/ctat_genome_lib_manifest.json. Files that are replaced
are kept under <genome_lib_dir>/__lib_manager/previous/ (unless --no_keep_previous), and
'upgrade-fusion-lib --revert' restores the previous fusion lib.

Uses only the python standard library. The external tools each command needs (perl, samtools,
minimap2, STAR, blastn, bedtools, ...) are included in the Docker/Singularity images of the CTAT
tool the supplement is for: run 'install-mutation-lib' with the ctat-mutations-DV image,
'install-vif-lib' with the CTAT-VirusIntegrationFinder image, and 'upgrade-fusion-lib' with the
STAR-Fusion image.
"""

import argparse
import datetime
import hashlib
import json
import logging
import os
import re
import shutil
import socket
import subprocess
import sys
import tarfile
import time
import urllib.parse
import urllib.request

UTILDIR = os.path.dirname(os.path.realpath(__file__))

DEFAULT_RESOURCE_URL = "https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB"
CATALOG_NAME = "ctat_resource_catalog.json"
MANIFEST_NAME = "ctat_genome_lib_manifest.json"
WORK_DIR_NAME = "__lib_manager"

## genome build, identified by the length of chr1 in ref_genome.fa.fai
CHR1_LENGTH_TO_BUILD = {
    248956422: ("GRCh38", "human"),
    249250621: ("GRCh37", "human"),
    248387328: ("T2T-CHM13", "human"),
    195154279: ("GRCm39", "mouse"),
    195471971: ("GRCm38", "mouse"),
}

FUSION_LIB_FILES = ("fusion_annot_lib.gz", "fusion_annot_lib.idx", "AnnotFilterRule.pm")

logger = logging.getLogger("ctat_genome_lib_manager")


class ManagerError(Exception):
    pass


#######################################################################################
## main
#######################################################################################

def main():

    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--genome_lib_dir", default=os.environ.get("CTAT_GENOME_LIB"),
                        help="path to ctat_genome_lib_build_dir (default: $CTAT_GENOME_LIB)")
    common.add_argument("--resource_url", default=os.environ.get("CTAT_RESOURCE_URL", DEFAULT_RESOURCE_URL),
                        help="CTAT resource lib location: a URL or a local directory "
                        "(default: $CTAT_RESOURCE_URL or {})".format(DEFAULT_RESOURCE_URL))
    common.add_argument("--catalog", default=None,
                        help="use this catalog file instead of <resource_url>/{}".format(CATALOG_NAME))
    common.add_argument("--debug", action="store_true", help="verbose logging")

    subparsers = parser.add_subparsers(dest="command")

    p = subparsers.add_parser("status", parents=[common], help="report what is installed")
    p.add_argument("--offline", action="store_true", help="do not check for newer releases")

    p = subparsers.add_parser("upgrade-fusion-lib", parents=[common],
                              help="install a CTAT human fusion annotation lib")
    p.add_argument("--release", default="latest", help="release name from the catalog (default: latest)")
    p.add_argument("--fusion_lib", default=None,
                   help="install this fusion lib file (.dat.gz) instead of a catalog release")
    p.add_argument("--annot_filter_rule", default=None,
                   help="with --fusion_lib: the AnnotFilterRule.pm to install with it")
    p.add_argument("--revert", action="store_true",
                   help="restore the fusion lib that was replaced by the last upgrade")
    p.add_argument("--force", action="store_true", help="reinstall even if this release is installed")
    p.add_argument("--allow_non_human", action="store_true",
                   help="install even though the genome lib does not look like a human genome lib")
    p.add_argument("--no_keep_previous", action="store_true",
                   help="do not keep the replaced files (saves about 2.5 GB; no --revert then)")

    p = subparsers.add_parser("install-mutation-lib", parents=[common],
                              help="install the CTAT mutation lib supplement")
    p.add_argument("--release", default="latest", help="release name from the catalog (default: latest)")
    p.add_argument("--tarball", default=None,
                   help="install from this mutation lib supplement tarball instead of a catalog release")
    p.add_argument("--CPU", type=int, default=4, help="threads (default: 4)")
    p.add_argument("--force", action="store_true", help="reinstall even if this release is installed")
    p.add_argument("--no_keep_previous", action="store_true",
                   help="remove an existing ctat_mutation_lib/ instead of keeping it")
    p.add_argument("--skip", action="append", default=[], metavar="NAME",
                   help="do not install this optional part of the release (eg. cravat_v3); repeatable. "
                   "'status' after an install, or an unknown name, lists the parts")
    p.add_argument("--no_carry_over_cosmic", action="store_true",
                   help="do not copy a COSMIC vcf from an existing ctat_mutation_lib/ into the new one")

    p = subparsers.add_parser("install-vif-lib", parents=[common],
                              help="install the virus insertion finding supplement")
    p.add_argument("--release", default="latest", help="release name from the catalog (default: latest)")
    p.add_argument("--virus_db", default=None,
                   help="use this virus database (multi-fasta) instead of a catalog release")
    p.add_argument("--CPU", type=int, default=4, help="threads (default: 4)")
    p.add_argument("--star_genome_generate_ram", type=int, default=40419136213,
                   help="STAR --limitGenomeGenerateRAM in bytes (default: 40419136213)")
    p.add_argument("--force", action="store_true", help="rebuild even if this release is installed")

    args = parser.parse_args()

    if not args.command:
        parser.print_help()
        sys.exit(1)

    logging.basicConfig(stream=sys.stderr,
                        format="%(asctime)s: %(levelname)s %(message)s",
                        level=logging.DEBUG if args.debug else logging.INFO)

    if not args.genome_lib_dir:
        sys.exit("Error, specify --genome_lib_dir (or set env var CTAT_GENOME_LIB)")
    args.genome_lib_dir = os.path.abspath(args.genome_lib_dir)
    if not os.path.isdir(args.genome_lib_dir):
        sys.exit("Error, not a directory: {}".format(args.genome_lib_dir))

    try:
        lib = GenomeLib(args.genome_lib_dir)
        if args.command == "status":
            cmd_status(lib, args)
        elif args.command == "upgrade-fusion-lib":
            cmd_upgrade_fusion_lib(lib, args)
        elif args.command == "install-mutation-lib":
            cmd_install_mutation_lib(lib, args)
        elif args.command == "install-vif-lib":
            cmd_install_vif_lib(lib, args)
    except ManagerError as e:
        logger.error(str(e))
        sys.exit(1)

    sys.exit(0)


#######################################################################################
## the genome lib
#######################################################################################

class GenomeLib:

    def __init__(self, path):
        self.path = path
        self.work_dir = os.path.join(path, WORK_DIR_NAME)
        self.manifest_file = os.path.join(path, MANIFEST_NAME)
        self.build, self.species = self._identify_genome()
        self._lock_dirs = []

    def file(self, *names):
        return os.path.join(self.path, *names)

    def _identify_genome(self):
        fai = self.file("ref_genome.fa.fai")
        if not os.path.exists(fai):
            return ("unknown", "unknown")
        with open(fai) as fh:
            for line in fh:
                vals = line.split("\t")
                if vals[0] in ("chr1", "1"):
                    return CHR1_LENGTH_TO_BUILD.get(int(vals[1]), ("unknown", "unknown"))
        return ("unknown", "unknown")

    def is_supplemented(self):
        return os.path.exists(self.file("supplemental", "manifest.json"))

    ## manifest of this utility

    def read_manifest(self):
        if os.path.exists(self.manifest_file):
            with open(self.manifest_file) as fh:
                return json.load(fh)
        return {"components": {}, "history": []}

    def record(self, component, info, action):
        manifest = self.read_manifest()
        info = dict(info)
        info["installed"] = now_str()
        manifest["components"][component] = info
        manifest["history"].append({"time": info["installed"], "action": action,
                                    "component": component,
                                    "release": info.get("release"),
                                    "host": socket.gethostname()})
        write_json_atomic(self.manifest_file, manifest)

    ## locking: one manager run at a time; also excludes supplement_ctat_genome_lib.pl when needed

    def lock(self, include_supplement_lock=False):
        os.makedirs(self.work_dir, exist_ok=True)
        lock_dirs = [os.path.join(self.work_dir, ".lock")]
        if include_supplement_lock:
            lock_dirs.append(self.file("supplemental", ".lock"))
        for lock_dir in lock_dirs:
            try:
                os.mkdir(lock_dir)
            except FileExistsError:
                owner = ""
                owner_file = os.path.join(lock_dir, "owner")
                if os.path.exists(owner_file):
                    with open(owner_file) as fh:
                        owner = fh.read().strip()
                self.unlock()
                raise ManagerError("{} exists: another update of this genome lib may be running{}.\n"
                                   "  If not (eg. that process no longer exists), remove that directory and try again."
                                   .format(lock_dir, " ({})".format(owner) if owner else ""))
            self._lock_dirs.append(lock_dir)
            with open(os.path.join(lock_dir, "owner"), "w") as ofh:
                ofh.write("ctat_genome_lib_manager.py, host {}, pid {}, started {}\n".format(
                    socket.gethostname(), os.getpid(), time.ctime()))

    def unlock(self):
        for lock_dir in reversed(self._lock_dirs):
            owner_file = os.path.join(lock_dir, "owner")
            if os.path.exists(owner_file):
                os.unlink(owner_file)
            if os.path.isdir(lock_dir):
                os.rmdir(lock_dir)
        self._lock_dirs = []

    def new_work_subdir(self, prefix):
        return make_unique_dir(os.path.join(self.work_dir, "{}.{}".format(prefix, timestamp())))

    def prune_previous(self, component, keep=None):
        """removes kept-aside files of earlier updates of this component, except 'keep'"""
        prev_root = os.path.join(self.work_dir, "previous")
        if not os.path.isdir(prev_root):
            return
        for name in os.listdir(prev_root):
            d = os.path.join(prev_root, name)
            if name.startswith(component + ".") and (keep is None or os.path.abspath(d) != os.path.abspath(keep)):
                logger.info("removing older kept-aside files: {}".format(d))
                shutil.rmtree(d)

    def previous_dir(self, component):
        os.makedirs(os.path.join(self.work_dir, "previous"), exist_ok=True)
        return make_unique_dir(os.path.join(self.work_dir, "previous", "{}.{}".format(component, timestamp())))


#######################################################################################
## status
#######################################################################################

def cmd_status(lib, args):

    print("CTAT genome lib: {}".format(lib.path))
    print("  genome: {} ({})".format(lib.build, lib.species))

    catalog = None
    if not args.offline:
        try:
            catalog = load_catalog(args)
        except ManagerError as e:
            print("  (could not read the resource catalog: {})".format(e))

    manifest = lib.read_manifest()
    components = manifest.get("components", {})

    ## fusion lib
    fusion_lib = lib.file("fusion_annot_lib.gz")
    if os.path.exists(fusion_lib):
        md5 = md5_file(fusion_lib)
        release = None
        if catalog:
            for name, rel in catalog.get("fusion_annot_lib", {}).get("releases", {}).items():
                if rel["fusion_annot_lib"]["md5"] == md5:
                    release = name
        if not release:
            release = components.get("fusion_annot_lib", {}).get("release", "unknown (not a catalog release)")
        print("  fusion annotation lib: {}".format(release))
        if catalog and lib.species == "human":
            latest = catalog.get("fusion_annot_lib", {}).get("latest")
            if latest and latest != release:
                print("    -> newer release available: {}  (upgrade-fusion-lib)".format(latest))
    else:
        print("  fusion annotation lib: not installed")

    ## supplemental gene models
    if lib.is_supplemented():
        with open(lib.file("supplemental", "manifest.json")) as fh:
            supp = json.load(fh)
        labels = [s.get("label", "?") for s in supp.get("supplements", [])]
        print("  supplemental gene models: {}".format(", ".join(labels) if labels else "none"))

    ## mutation lib
    mut_dir = lib.file("ctat_mutation_lib")
    if os.path.isdir(mut_dir):
        rel = components.get("mutation_lib", {}).get("release", "installed (release unknown)")
        cosmic = "with COSMIC" if os.path.exists(os.path.join(mut_dir, "cosmic.vcf.gz")) else "without COSMIC"
        integrated = os.path.exists(os.path.join(mut_dir, "refGene.sort.bed.gz.tbi"))
        extras = components.get("mutation_lib", {}).get("parts",
                                                           sorted(components.get("mutation_lib", {}).get("extras", {})))
        print("  mutation lib: {} ({}{}{})".format(rel, cosmic, "; with " + ", ".join(extras) if extras else "",
                                                  "" if integrated else ", NOT integrated"))
    else:
        print("  mutation lib: not installed  (install-mutation-lib)")
    if catalog and os.path.isdir(mut_dir):
        latest = catalog.get("mutation_lib", {}).get(lib.build, {}).get("latest")
        rel = components.get("mutation_lib", {}).get("release")
        if latest and latest != rel:
            print("    -> newer release available: {}  (install-mutation-lib)".format(latest))

    ## VIF
    if os.path.exists(lib.file("VIF", "hg_plus_viraldb.fasta.star.idx", "SA")):
        rel = components.get("vif_lib", {}).get("release", "installed (release unknown)")
        print("  virus insertion finding lib: {}".format(rel))
    else:
        print("  virus insertion finding lib: not installed  (install-vif-lib)")

    ## newer genome lib
    if catalog:
        latest_lib = catalog.get("genome_libs", {}).get(lib.build, {}).get("latest")
        if latest_lib:
            print("  latest {} CTAT genome lib: {}".format(lib.build, latest_lib))


#######################################################################################
## upgrade-fusion-lib
#######################################################################################

def cmd_upgrade_fusion_lib(lib, args):

    if args.revert:
        return revert_fusion_lib(lib)

    if lib.species != "human" and not args.allow_non_human:
        raise ManagerError("the CTAT fusion annotation lib is for human genome libs; this lib's genome is {}. "
                           "(use --allow_non_human to override)".format(lib.build))

    for f in ("ref_annot.gtf.gene_spans",):
        if not os.path.exists(lib.file(f)):
            raise ManagerError("genome lib is missing {}".format(lib.file(f)))

    if args.fusion_lib:
        if not args.annot_filter_rule:
            raise ManagerError("--fusion_lib requires --annot_filter_rule (the filter rule must match the lib's annotation tags)")
        release_name = os.path.basename(args.fusion_lib)
        new_lib_file = os.path.abspath(args.fusion_lib)
        new_rule_file = os.path.abspath(args.annot_filter_rule)
        new_lib_md5 = md5_file(new_lib_file)
        rel = {}
    else:
        catalog = load_catalog(args)
        section = catalog.get("fusion_annot_lib", {})
        release_name = section.get("latest") if args.release == "latest" else args.release
        rel = section.get("releases", {}).get(release_name)
        if not rel:
            raise ManagerError("no fusion annotation lib release '{}' in the catalog (available: {})".format(
                release_name, ", ".join(section.get("releases", {}).keys())))
        new_lib_md5 = rel["fusion_annot_lib"]["md5"]

    ## already installed?
    current = lib.file("fusion_annot_lib.gz")
    if os.path.exists(current) and not args.force and md5_file(current) == new_lib_md5:
        logger.info("fusion annotation lib {} is already installed (use --force to reinstall)".format(release_name))
        return

    supplemented = lib.is_supplemented()

    lib.lock(include_supplement_lock=supplemented)
    try:
        staging = lib.new_work_subdir("staging.fusion_annot_lib")

        if not args.fusion_lib:
            download_dir = os.path.join(lib.work_dir, "downloads")
            new_lib_file = fetch(args, rel["fusion_annot_lib"], download_dir)
            new_rule_file = fetch(args, rel["annot_filter_rule"], download_dir)

        staged = {
            "fusion_annot_lib.gz": os.path.join(staging, "fusion_annot_lib.gz"),
            "AnnotFilterRule.pm": os.path.join(staging, "AnnotFilterRule.pm"),
            "fusion_annot_lib.idx": os.path.join(staging, "fusion_annot_lib.idx"),
        }
        shutil.copyfile(new_lib_file, staged["fusion_annot_lib.gz"])
        shutil.copyfile(new_rule_file, staged["AnnotFilterRule.pm"])
        check_perl_syntax(staged["AnnotFilterRule.pm"])

        ## index for the lib as it is now (includes any supplemental genes)
        build_fusion_annot_index(lib.file("ref_annot.gtf.gene_spans"), staged["fusion_annot_lib.gz"],
                                 staged["fusion_annot_lib.idx"])
        check_fusion_annot_index(staged["fusion_annot_lib.idx"], lib.species == "human")

        if supplemented:
            ## the supplement utility rebuilds fusion_annot_lib.idx from fusion_annot_lib.idx.bkup (the index
            ## of the original, unsupplemented lib), and revert restores that file: give it the new lib too.
            if not os.path.exists(lib.file("fusion_annot_lib.idx.bkup")):
                raise ManagerError("supplemented genome lib, but {} is missing".format(lib.file("fusion_annot_lib.idx.bkup")))
            spans_orig = lib.file("ref_annot.gtf.gene_spans.bkup")
            if not os.path.exists(spans_orig):
                spans_orig = lib.file("ref_annot.gtf.gene_spans")
            staged["fusion_annot_lib.idx.bkup"] = os.path.join(staging, "fusion_annot_lib.idx.bkup")
            build_fusion_annot_index(spans_orig, staged["fusion_annot_lib.gz"], staged["fusion_annot_lib.idx.bkup"])
            check_fusion_annot_index(staged["fusion_annot_lib.idx.bkup"], lib.species == "human")

        ## swap in
        prev_dir = None if args.no_keep_previous else lib.previous_dir("fusion_annot_lib")
        install_files(lib, staged, prev_dir)

        if supplemented:
            update_supplement_backup_md5(lib, "fusion_annot_lib.idx", md5_file(lib.file("fusion_annot_lib.idx.bkup")))

        shutil.rmtree(staging)

        run_cmd([os.path.join(UTILDIR, "validate_ctat_genome_lib.pl"), lib.path])

        info = {"release": release_name,
                "fusion_annot_lib_md5": new_lib_md5,
                "annot_filter_rule_md5": md5_file(lib.file("AnnotFilterRule.pm")),
                "previous": prev_dir}
        for k in ("source", "notes"):
            if k in rel:
                info[k] = rel[k]
        lib.record("fusion_annot_lib", info, "upgrade-fusion-lib")
        lib.prune_previous("fusion_annot_lib", keep=prev_dir)

    finally:
        lib.unlock()

    logger.info("Done. Fusion annotation lib {} installed in {}".format(release_name, lib.path))
    if prev_dir:
        logger.info("The replaced files are in {}; restore them with: upgrade-fusion-lib --revert".format(prev_dir))


def revert_fusion_lib(lib):

    manifest = lib.read_manifest()
    info = manifest.get("components", {}).get("fusion_annot_lib", {})
    prev_dir = info.get("previous")
    if not prev_dir or not os.path.isdir(prev_dir):
        raise ManagerError("no previous fusion annotation lib recorded to revert to")

    supplemented = lib.is_supplemented()
    has_bkup = os.path.exists(os.path.join(prev_dir, "fusion_annot_lib.idx.bkup"))
    if supplemented != has_bkup:
        raise ManagerError("the genome lib's supplemental gene models were {} since the last fusion lib upgrade; "
                           "cannot revert the fusion lib safely".format("added" if supplemented else "reverted"))

    lib.lock(include_supplement_lock=supplemented)
    try:
        staged = {}
        for name in os.listdir(prev_dir):
            staged[name] = os.path.join(prev_dir, name)
        new_prev = lib.previous_dir("fusion_annot_lib")
        install_files(lib, staged, new_prev)
        os.rmdir(prev_dir)
        if supplemented:
            update_supplement_backup_md5(lib, "fusion_annot_lib.idx", md5_file(lib.file("fusion_annot_lib.idx.bkup")))
        run_cmd([os.path.join(UTILDIR, "validate_ctat_genome_lib.pl"), lib.path])

        restored = manifest.get("history", [])
        prior_release = "unknown"
        for h in reversed(restored[:-1] if restored else []):
            if h.get("component") == "fusion_annot_lib":
                prior_release = h.get("release", "unknown")
                break
        lib.record("fusion_annot_lib",
                   {"release": prior_release,
                    "fusion_annot_lib_md5": md5_file(lib.file("fusion_annot_lib.gz")),
                    "previous": new_prev},
                   "upgrade-fusion-lib --revert")
        lib.prune_previous("fusion_annot_lib", keep=new_prev)
    finally:
        lib.unlock()

    logger.info("Reverted the fusion annotation lib; the replaced files are in {}".format(new_prev))


def build_fusion_annot_index(gene_spans, fusion_lib_gz, out_idx):
    ## the indexer decompresses the key pairs only when the filename ends in .gz
    assert fusion_lib_gz.endswith(".gz")
    logger.info("building fusion annotation index {} (takes a while)".format(out_idx))
    run_cmd([os.path.join(UTILDIR, "build_fusion_annot_db_index.pl"),
             "--gene_spans", gene_spans,
             "--key_pairs", fusion_lib_gz,
             "--out_db_file", out_idx])


def check_fusion_annot_index(idx_file, check_human_fusion):
    keys = ["geneABC--geneXYZ"]
    if check_human_fusion:
        keys.append("BCR--ABL1")
    out = run_cmd([os.path.join(UTILDIR, "fusion_annot_lookup.pl"), idx_file] + keys, capture=True)
    vals = dict(line.split("\t", 1) for line in out.splitlines() if "\t" in line)
    if vals.get("geneABC--geneXYZ", ".") == ".":
        raise ManagerError("fusion annotation index {} does not work".format(idx_file))
    if check_human_fusion and "Mitelman" not in vals.get("BCR--ABL1", ""):
        raise ManagerError("fusion annotation index {} lacks the expected BCR--ABL1 annotations".format(idx_file))


def check_perl_syntax(pm_file):
    run_cmd(["perl", "-c", pm_file], capture=True)


def install_files(lib, staged, prev_dir):
    """
    Moves each staged file into the genome lib. A replaced file is kept in prev_dir (when given).
    Files are replaced by rename, never rewritten in place: lib files may be hard links shared with
    other copies of the lib.
    """
    for name, src in staged.items():
        dest = lib.file(name)
        if prev_dir and (os.path.exists(dest) or os.path.islink(dest)):
            os.rename(dest, os.path.join(prev_dir, name))
        os.replace(src, dest)
        logger.info("installed {}".format(dest))


def update_supplement_backup_md5(lib, file_name, md5):
    """records the new checksum of <file_name>.bkup in supplemental/manifest.json"""
    supp_manifest_file = lib.file("supplemental", "manifest.json")
    with open(supp_manifest_file) as fh:
        supp_manifest = json.load(fh)
    backups = supp_manifest.setdefault("backups", {})
    if file_name not in backups:
        raise ManagerError("{} does not record a backup of {}".format(supp_manifest_file, file_name))
    backups[file_name] = md5
    write_json_atomic(supp_manifest_file, supp_manifest, sort_keys=True, indent=3)


#######################################################################################
## install-mutation-lib
#######################################################################################

MUTATION_LIB_TOOLS = ["perl", "bgzip", "tabix", "sort"]

def cmd_install_mutation_lib(lib, args):

    if args.tarball:
        release_name = os.path.basename(args.tarball)
        rel = {}
    else:
        catalog = load_catalog(args)
        section = catalog.get("mutation_lib", {}).get(lib.build)
        if not section:
            raise ManagerError("no CTAT mutation lib is available for genome {} (available for: {})".format(
                lib.build, ", ".join(catalog.get("mutation_lib", {}).keys())))
        release_name = section["latest"] if args.release == "latest" else args.release
        rel = section.get("releases", {}).get(release_name)
        if not rel:
            raise ManagerError("no mutation lib release '{}' for {} in the catalog".format(release_name, lib.build))

    ## an optional part can be several files (eg. a vcf and its index), given by entries with the same "part";
    ## an entry without "part" is a part by itself. --skip names parts, so a file is never installed without
    ## the rest of its part.
    part_names = []
    for e in rel.get("extras", []):
        if extra_part(e) not in part_names:
            part_names.append(extra_part(e))
    unknown = set(args.skip) - set(part_names)
    if unknown:
        raise ManagerError("--skip {}: not a part of this release (parts: {})".format(
            ", ".join(sorted(unknown)), ", ".join(part_names) or "none"))

    installed = lib.read_manifest().get("components", {}).get("mutation_lib", {})
    ## installed already: the same release, from the same tarball, with the same optional parts
    wanted_extras = {e["name"]: e["md5"] for e in rel.get("extras", []) if extra_part(e) not in args.skip}
    if (installed.get("release") == release_name and os.path.isdir(lib.file("ctat_mutation_lib"))
            and installed.get("tarball_md5") == rel.get("tarball", {}).get("md5")
            and installed.get("extras", {}) == wanted_extras
            and not args.force):
        logger.info("mutation lib {} is already installed (use --force to reinstall)".format(release_name))
        return

    ## tools
    tools = list(MUTATION_LIB_TOOLS)
    if not os.path.exists(lib.file("ref_genome.dict")):
        tools.append("samtools")
    if not os.path.exists(lib.file("ref_genome.fa.mm2")):
        tools.append("minimap2")
    if not os.path.exists(lib.file("ref_annot.gtf.mm2.splice.bed")):
        tools.append("k8")
    require_tools(tools, "the ctat-mutations-DV Docker/Singularity image")

    lib.lock()
    try:
        if args.tarball:
            tarball = os.path.abspath(args.tarball)
        else:
            tarball = fetch(args, rel["tarball"], os.path.join(lib.work_dir, "downloads"))

        staging = lib.new_work_subdir("staging.mutation_lib")
        logger.info("unpacking {}".format(tarball))
        safe_extract(tarball, staging, "ctat_mutation_lib")
        mut_dir = os.path.join(staging, "ctat_mutation_lib")
        if not os.path.exists(os.path.join(mut_dir, "properties.json")):
            raise ManagerError("{} does not look like a ctat mutation lib (no ctat_mutation_lib/properties.json)".format(tarball))

        ## carry over a COSMIC vcf the user added (COSMIC is not distributed with the mutation lib)
        old_mut_dir = lib.file("ctat_mutation_lib")
        if not args.no_carry_over_cosmic and os.path.exists(os.path.join(old_mut_dir, "cosmic.vcf.gz")):
            for f in ("cosmic.vcf.gz", "cosmic.vcf.gz.csi", "cosmic.vcf.gz.tbi"):
                src = os.path.join(old_mut_dir, f)
                if os.path.exists(src):
                    shutil.copyfile(src, os.path.join(mut_dir, f))
            logger.info("copied cosmic.vcf.gz from the existing ctat_mutation_lib/ (use --no_carry_over_cosmic to leave it out)")

        integrate_mutation_lib(lib, mut_dir, args.CPU)

        ## optional parts of the release (eg. an OpenCRAVAT module library, an AlphaMissense vcf), each either
        ## a file put in ctat_mutation_lib/ or a tar archive holding one directory of ctat_mutation_lib/.
        ## A part already installed from the same file is moved over instead of being downloaded again.
        extras = rel.get("extras", [])
        installed_extras = installed.get("extras", {})
        extras_md5 = {}
        parts_installed = []
        reuse = []
        for extra in extras:
            name, dest, part = extra["name"], extra["dest"], extra_part(extra)
            if part in args.skip:
                logger.info("not installing {} (--skip {})".format(dest, part))
                continue
            if extra.get("note") and part not in parts_installed:
                logger.info("{}: {}".format(part, extra["note"]))
            if part not in parts_installed:
                parts_installed.append(part)
            old_path = os.path.join(old_mut_dir, dest)
            if not args.force and installed_extras.get(name) == extra["md5"] and os.path.exists(old_path):
                reuse.append(dest)
            else:
                downloaded = fetch(args, extra, os.path.join(lib.work_dir, "downloads"))
                if extra.get("type") == "tar":
                    logger.info("unpacking {} (takes a while)".format(downloaded))
                    safe_extract(downloaded, mut_dir, dest)
                    os.unlink(downloaded)
                else:
                    os.replace(downloaded, os.path.join(mut_dir, dest))
            extras_md5[name] = extra["md5"]

        ## swap in
        for dest in reuse:
            logger.info("keeping the installed {} (same release)".format(dest))
            os.rename(os.path.join(old_mut_dir, dest), os.path.join(mut_dir, dest))
        if os.path.exists(old_mut_dir):
            if args.no_keep_previous:
                trash = old_mut_dir + ".removing.{}".format(timestamp())
                os.rename(old_mut_dir, trash)
                os.rename(mut_dir, old_mut_dir)
                shutil.rmtree(trash)
                prev = None
            else:
                prev = lib.previous_dir("mutation_lib")
                os.rename(old_mut_dir, os.path.join(prev, "ctat_mutation_lib"))
                os.rename(mut_dir, old_mut_dir)
        else:
            os.rename(mut_dir, old_mut_dir)
            prev = None
        os.rmdir(staging)
        if not args.tarball:
            os.unlink(tarball)  # the downloaded copy

        info = {"release": release_name, "previous": prev,
                "cosmic": os.path.exists(os.path.join(old_mut_dir, "cosmic.vcf.gz")),
                "extras": extras_md5, "parts": parts_installed}
        if rel.get("tarball", {}).get("md5"):
            info["tarball_md5"] = rel["tarball"]["md5"]
        lib.record("mutation_lib", info, "install-mutation-lib")
        lib.prune_previous("mutation_lib", keep=prev)
    finally:
        lib.unlock()

    logger.info("Done. Mutation lib {} installed in {}".format(release_name, old_mut_dir))
    if prev:
        logger.info("The previous ctat_mutation_lib/ is in {}".format(prev))


def integrate_mutation_lib(lib, mut_dir, cpu):
    """The steps of ctat-mutations mutation_lib_prep/ctat-mutation-lib-integration.py."""

    ref_fa = lib.file("ref_genome.fa")
    ref_gtf = lib.file("ref_annot.gtf")
    mutlib_util = os.path.join(UTILDIR, "mutation_lib")

    ref_dict = lib.file("ref_genome.dict")
    if not os.path.exists(ref_dict):
        logger.info("creating {}".format(ref_dict))
        run_cmd(["samtools", "dict", "-u", "ref_genome.fa", "-o", ref_dict + ".tmp", ref_fa])
        os.replace(ref_dict + ".tmp", ref_dict)

    logger.info("extracting splice-adjacent regions")
    bed = os.path.join(mut_dir, "ref_annot.splice_adj.bed")
    run_shell("{} {} > {}".format(sh_quote(os.path.join(mutlib_util, "gencode_gtf_to_splice_adjacent_regions.pl")),
                                  sh_quote(ref_gtf), sh_quote(bed)))
    bgzip_and_index_bed(bed, cpu)

    logger.info("preparing gene regions bed")
    unsorted_bed = os.path.join(mut_dir, "refGene.bed")
    sorted_bed = os.path.join(mut_dir, "refGene.sort.bed")
    run_shell("{} {} > {}".format(sh_quote(os.path.join(mutlib_util, "gencode_gtf_to_bed.pl")),
                                  sh_quote(ref_gtf), sh_quote(unsorted_bed)))
    run_shell("LC_ALL=C sort -k 1,1 -k2,2g -k3,3g < {} > {}".format(sh_quote(unsorted_bed), sh_quote(sorted_bed)))
    os.unlink(unsorted_bed)
    bgzip_and_index_bed(sorted_bed, cpu)

    mm2_idx = lib.file("ref_genome.fa.mm2")
    if not os.path.exists(mm2_idx):
        logger.info("building minimap2 index {}".format(mm2_idx))
        run_cmd(["minimap2", "-t", str(cpu), "-d", mm2_idx + ".tmp", ref_fa])
        os.replace(mm2_idx + ".tmp", mm2_idx)

    splice_bed = lib.file("ref_annot.gtf.mm2.splice.bed")
    if not os.path.exists(splice_bed):
        logger.info("creating {}".format(splice_bed))
        run_shell("k8 {} gff2bed {} > {}".format(sh_quote(os.path.join(UTILDIR, "paftools.ctat.js")),
                                                 sh_quote(ref_gtf), sh_quote(splice_bed + ".tmp")))
        os.replace(splice_bed + ".tmp", splice_bed)


def bgzip_and_index_bed(bed, cpu):
    run_cmd(["bgzip", "-f", "-@", str(cpu), bed])
    run_cmd(["tabix", "-f", "-p", "bed", bed + ".gz"])


#######################################################################################
## install-vif-lib
#######################################################################################

VIF_TOOLS = ["samtools", "makeblastdb", "blastn", "bedtools", "STAR"]

def cmd_install_vif_lib(lib, args):

    if lib.species != "human":
        logger.warning("the virus insertion finding lib is meant for human genome libs (this one: {})".format(lib.build))

    if args.virus_db:
        release_name = os.path.basename(args.virus_db)
        rel = {}
    else:
        catalog = load_catalog(args)
        section = catalog.get("vif_lib", {})
        release_name = section["latest"] if args.release == "latest" else args.release
        rel = section.get("releases", {}).get(release_name)
        if not rel:
            raise ManagerError("no virus insertion finding lib release '{}' in the catalog".format(release_name))

    installed = lib.read_manifest().get("components", {}).get("vif_lib", {})
    star_idx = lib.file("VIF", "hg_plus_viraldb.fasta.star.idx")
    if (installed.get("release") == release_name and os.path.exists(os.path.join(star_idx, "SA"))
            and not args.force):
        logger.info("virus insertion finding lib {} is already installed (use --force to rebuild)".format(release_name))
        return

    require_tools(VIF_TOOLS, "the CTAT-VirusIntegrationFinder Docker/Singularity image")

    lib.lock()
    try:
        if args.virus_db:
            virus_db_src = os.path.abspath(args.virus_db)
        else:
            virus_db_src = fetch(args, rel["virus_db"], os.path.join(lib.work_dir, "downloads"))

        vif_dir = lib.file("VIF")
        checkpoints = Checkpoints(os.path.join(vif_dir, "__checkpts.dir"))
        if args.force or installed.get("release") != release_name:
            checkpoints.reset()
        os.makedirs(vif_dir, exist_ok=True)

        ref_fa = lib.file("ref_genome.fa")
        ref_gtf = lib.file("ref_annot.gtf")
        virus_db = os.path.join(vif_dir, "virus_db.fasta")

        logger.info("installing the virus database")
        checkpoints.run("cp_virus_to_VIF.ok", lambda: copy_atomic(virus_db_src, virus_db))
        checkpoints.run("faidx_virusdb.ok", lambda: run_cmd(["samtools", "faidx", virus_db]))

        logger.info("finding virus-homologous regions of the genome")
        blast_db = os.path.join(vif_dir, "ref_genome.blastdb")
        checkpoints.run("makeblastableref.ok",
                        lambda: run_cmd(["makeblastdb", "-in", ref_fa, "-dbtype", "nucl", "-out", blast_db]))
        blastn_out = os.path.join(vif_dir, "genome_virus_blastn.outfmt6")
        checkpoints.run("blastnvirustogenome.ok",
                        lambda: run_shell("blastn -query {} -db {} -outfmt 6 -evalue 1e-10 -num_threads {} > {}".format(
                            sh_quote(virus_db), sh_quote(blast_db), args.CPU, sh_quote(blastn_out))))

        logger.info("masking virus-homologous regions of the genome")
        mask_bed = blastn_out + ".bed"
        checkpoints.run("virus_homology_bed.ok", lambda: blast_hits_to_bed(blastn_out, mask_bed, 90.0))
        masked_fa = os.path.join(vif_dir, "ref_genome.virus_masked.fa")
        checkpoints.run("virusmaskingrefgenome.ok",
                        lambda: run_cmd(["bedtools", "maskfasta", "-fi", ref_fa, "-fo", masked_fa, "-bed", mask_bed]))

        combined_fa = os.path.join(vif_dir, "hg_plus_viraldb.fasta")
        logger.info("combining the masked genome and the virus database into {}".format(combined_fa))
        checkpoints.run("combineMaskedGenomeWithViruses.ok",
                        lambda: run_shell("cat {} {} > {}".format(sh_quote(masked_fa), sh_quote(virus_db), sh_quote(combined_fa))))
        checkpoints.run("combinedgenomes.faidx.ok", lambda: run_cmd(["samtools", "faidx", combined_fa]))

        logger.info("building the STAR index {} (takes a few hours and about 40 GB of RAM)".format(star_idx))

        def build_star_index():
            if os.path.exists(star_idx):
                shutil.rmtree(star_idx)
            os.makedirs(star_idx)
            star_tmp = os.path.join(vif_dir, "_STARtmp")
            if os.path.exists(star_tmp):
                shutil.rmtree(star_tmp)
            run_cmd(["STAR", "--runMode", "genomeGenerate",
                     "--runThreadN", str(args.CPU),
                     "--genomeDir", star_idx,
                     "--genomeFastaFiles", combined_fa,
                     "--limitGenomeGenerateRAM", str(args.star_genome_generate_ram),
                     "--sjdbGTFfile", ref_gtf,
                     "--sjdbOverhang", "100",
                     "--outTmpDir", star_tmp,
                     "--outFileNamePrefix", os.path.join(vif_dir, "star_genome_generate.")])
        checkpoints.run("buildCombinedIndex.ok", build_star_index)

        ## intermediates no longer needed
        for f in os.listdir(vif_dir):
            if f.startswith("ref_genome.blastdb.") or f == "ref_genome.virus_masked.fa":
                os.unlink(os.path.join(vif_dir, f))

        info = {"release": release_name, "virus_db_md5": md5_file(virus_db)}
        lib.record("vif_lib", info, "install-vif-lib")
    finally:
        lib.unlock()

    logger.info("Done. Virus insertion finding lib {} installed in {}".format(release_name, vif_dir))


def blast_hits_to_bed(blastn_out, bed_file, min_pct_id):
    with open(blastn_out) as fh, open(bed_file + ".tmp", "w") as ofh:
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            if len(vals) < 10:
                continue
            chrom, pct_id, end5, end3 = vals[1], float(vals[2]), int(vals[8]), int(vals[9])
            if pct_id < min_pct_id:
                continue
            lend, rend = min(end5, end3), max(end5, end3)
            ofh.write("{}\t{}\t{}\n".format(chrom, lend - 1, rend))
    os.replace(bed_file + ".tmp", bed_file)


class Checkpoints:

    def __init__(self, path):
        self.path = path

    def reset(self):
        if os.path.isdir(self.path):
            shutil.rmtree(self.path)

    def run(self, name, func):
        os.makedirs(self.path, exist_ok=True)
        ok_file = os.path.join(self.path, name)
        if os.path.exists(ok_file):
            logger.info("  (already done: {})".format(name))
            return
        func()
        with open(ok_file, "w") as ofh:
            ofh.write(now_str() + "\n")


#######################################################################################
## catalog and downloads
#######################################################################################

def load_catalog(args):
    if args.catalog:
        source = args.catalog
    else:
        source = join_resource(args.resource_url, CATALOG_NAME)
    logger.debug("reading catalog {}".format(source))
    try:
        if is_url(source):
            with urllib.request.urlopen(source, timeout=60) as resp:
                catalog = json.loads(resp.read().decode("utf-8"))
        else:
            with open(source) as fh:
                catalog = json.load(fh)
    except Exception as e:
        raise ManagerError("cannot read the resource catalog {}: {}".format(source, e))
    if catalog.get("catalog_format") != 1:
        raise ManagerError("unsupported catalog format in {}; update ctat-genome-lib-builder".format(source))
    return catalog


def fetch(args, entry, dest_dir):
    """downloads (or copies) a catalog file to dest_dir and checks its md5; returns the local path"""
    os.makedirs(dest_dir, exist_ok=True)
    src = join_resource(args.resource_url, entry["path"])
    dest = os.path.join(dest_dir, os.path.basename(entry["path"]))
    expected_md5 = entry["md5"]

    if os.path.exists(dest) and md5_file(dest) == expected_md5:
        logger.info("already downloaded: {}".format(dest))
        return dest

    partial = dest + ".partial"
    attempts = 3
    for attempt in range(1, attempts + 1):
        try:
            if is_url(src):
                download(src, partial, entry.get("size"))
            else:
                logger.info("copying {}".format(src))
                shutil.copyfile(src, partial)
            break
        except Exception as e:
            if attempt == attempts:
                raise ManagerError("cannot retrieve {}: {}".format(src, e))
            logger.warning("retrieving {} failed ({}); retrying".format(src, e))
            time.sleep(10 * attempt)

    md5 = md5_file(partial)
    if md5 != expected_md5:
        os.unlink(partial)
        raise ManagerError("checksum mismatch for {}: expected {}, got {}".format(src, expected_md5, md5))
    os.replace(partial, dest)
    return dest


def download(url, dest, expected_size=None):
    """downloads url to dest, resuming a partial download when the server supports it"""
    offset = os.path.getsize(dest) if os.path.exists(dest) else 0
    if expected_size and offset >= expected_size:
        offset = 0
        os.unlink(dest)
    req = urllib.request.Request(url, headers={"User-Agent": "ctat_genome_lib_manager"})
    if offset:
        req.add_header("Range", "bytes={}-".format(offset))
    with urllib.request.urlopen(req, timeout=120) as resp:
        if offset and resp.status != 206:
            offset = 0  # server ignored the range request: start over
        total = expected_size or (offset + int(resp.headers.get("Content-Length", 0)))
        logger.info("downloading {}{}".format(url, " ({})".format(human_size(total)) if total else ""))
        done = offset
        next_report = time.time() + 60
        with open(dest, "ab" if offset else "wb") as ofh:
            while True:
                chunk = resp.read(1 << 20)
                if not chunk:
                    break
                ofh.write(chunk)
                done += len(chunk)
                if time.time() >= next_report:
                    if total:
                        logger.info("  {:.0f}% of {}".format(100.0 * done / total, os.path.basename(dest)))
                    next_report = time.time() + 60
    if expected_size and os.path.getsize(dest) != expected_size:
        raise IOError("incomplete download: {} of {} bytes".format(os.path.getsize(dest), expected_size))


def is_url(s):
    return re.match(r"^(https?|ftp)://", s) is not None


def join_resource(base, rel_path):
    if base.startswith("file://"):
        base = urllib.parse.urlparse(base).path
    if is_url(base):
        return base.rstrip("/") + "/" + rel_path
    return os.path.join(base, rel_path)


def extra_part(extra):
    return extra.get("part", extra["name"])


def safe_extract(tarball, dest, required_top_dir):
    """extracts tarball into dest; every member must lie within required_top_dir/"""
    with tarfile.open(tarball) as tf:
        members = tf.getmembers()
        for m in members:
            name = os.path.normpath(m.name)
            if name.startswith("/") or name.startswith("..") or (name != required_top_dir and not name.startswith(required_top_dir + "/")):
                raise ManagerError("unexpected path in {}: {}".format(tarball, m.name))
            if m.issym() or m.islnk():
                target = os.path.normpath(os.path.join(os.path.dirname(name), m.linkname)) if m.issym() else os.path.normpath(m.linkname)
                if target.startswith("/") or target.startswith("..") or not target.startswith(required_top_dir + "/"):
                    raise ManagerError("unexpected link in {}: {} -> {}".format(tarball, m.name, m.linkname))
            elif not (m.isfile() or m.isdir()):
                raise ManagerError("unexpected entry type in {}: {}".format(tarball, m.name))
        tf.extractall(dest, members=members)


#######################################################################################
## utilities
#######################################################################################

def require_tools(tools, where):
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        raise ManagerError("required tools not found: {}. Run this command with {}, "
                           "or install them.".format(", ".join(missing), where))


def run_cmd(cmd, capture=False):
    logger.debug("running: {}".format(" ".join(cmd)))
    try:
        if capture:
            return subprocess.run(cmd, check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout
        subprocess.run(cmd, check=True)
    except FileNotFoundError:
        raise ManagerError("cannot run {}: not found".format(cmd[0]))
    except subprocess.CalledProcessError as e:
        raise ManagerError("command failed (exit {}): {}".format(e.returncode, " ".join(cmd)))


def run_shell(cmdstr):
    logger.debug("running: {}".format(cmdstr))
    ret = subprocess.run(["bash", "-o", "pipefail", "-c", cmdstr])
    if ret.returncode != 0:
        raise ManagerError("command failed (exit {}): {}".format(ret.returncode, cmdstr))


def sh_quote(s):
    return "'" + s.replace("'", "'\\''") + "'"


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def copy_atomic(src, dest):
    shutil.copyfile(src, dest + ".tmp")
    os.replace(dest + ".tmp", dest)


def write_json_atomic(path, data, sort_keys=False, indent=2):
    tmp = "{}.tmp.{}".format(path, os.getpid())
    with open(tmp, "w") as ofh:
        json.dump(data, ofh, indent=indent, sort_keys=sort_keys)
        ofh.write("\n")
    os.replace(tmp, path)


def human_size(n):
    for unit, size in (("GB", 1e9), ("MB", 1e6), ("KB", 1e3)):
        if n >= size:
            return "{:.1f} {}".format(n / size, unit)
    return "{} bytes".format(n)


def make_unique_dir(base):
    d, n = base, 1
    while True:
        try:
            os.makedirs(d)
            return d
        except FileExistsError:
            n += 1
            d = "{}.{}".format(base, n)


def timestamp():
    return datetime.datetime.now().strftime("%Y%m%d-%H%M%S")


def now_str():
    return datetime.datetime.now().isoformat(timespec="seconds")


if __name__ == "__main__":
    main()
