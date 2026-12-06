"""Deploys the hprc256-locus-lookup service to Cloud Run.

The service serves the rows of one locus to TRExplorer locus pages from one of two tables in
gs://tandem-repeat-explorer, chosen by the request's source parameter: the HPRC256 per-sample values
and allele sequences (the default), or the per-genome allele sizes and allele sequences from 305
assembled genomes (source=asm305). A response lists the table's sample ids in code order, and one
entry per sample whose code is the sample's position in that list in hexadecimal: 2 digits for the
256 HPRC256 samples, 3 digits (000 to 130) for the 305 Asm305 genomes. Each table is a data file with
one gzip member per row, and a tabix-indexed row index that gives each row's byte range. The service is a plain Node.js HTTP server: Google Cloud buildpacks build this
folder and start it with `npm start`.

    python3 deploy.py            # production: builds and deploys a revision that takes all traffic
    python3 deploy.py --dev      # builds and deploys a revision tagged 'dev' that takes no traffic,
                                 #   served only at the tagged URL that gcloud prints
    python3 deploy.py --promote  # moves all traffic to the revision tagged 'dev', without rebuilding

A --dev deploy can be tried at its tagged URL before --promote puts that exact revision into
production.

Deploy order: the published locus pages accept an Asm305 response only when its sampleIdsInCodeOrder
and perSampleEntries are empty, and they leave the Allele Sequences section empty when given the 305
per-genome entries with 3-digit codes that this version returns. Until a website whose
website/utils_for_hprc256_per_sample_data.html accepts those entries is published, deploy this
version only with --dev, and don't run a production deploy or --promote.
"""

import argparse
import subprocess
import sys
from pathlib import Path

GCLOUD_PROJECT = "cmg-analysis"
REGION = "us-central1"
SERVICE = "hprc256-locus-lookup"
SOURCE_DIR = Path(__file__).resolve().parent


def run(command):
    """Prints and runs a command, exiting if it fails.

    Args:
        command: the command and its arguments, as a list of strings.
    """
    print(" ".join(command))
    if subprocess.run(command).returncode != 0:
        sys.exit(f"Command failed: {' '.join(command)}")


def service_exists():
    """Returns whether the Cloud Run service has been created.

    Exits with gcloud's error message when gcloud fails for another reason than a missing service (for example a
    permission error), so such a failure isn't mistaken for a service that doesn't exist yet.
    """
    result = subprocess.run(
        ["gcloud", "run", "services", "describe", SERVICE, f"--project={GCLOUD_PROJECT}", f"--region={REGION}",
         "--format=value(metadata.name)"],
        capture_output=True, text=True)
    if result.returncode == 0:
        return True
    if "Cannot find service" in result.stderr:
        return False
    sys.exit(f"Checking whether {SERVICE} exists failed:\n{result.stderr}")


def main():
    """Deploys a production or dev revision, or promotes the dev revision, as the command line asks."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dev", action="store_true", help="Deploy a no-traffic revision tagged 'dev'")
    mode.add_argument("--promote", action="store_true", help="Move all traffic to the revision tagged 'dev'")
    args = parser.parse_args()

    if args.promote:
        run(["gcloud", "run", "services", "update-traffic", SERVICE, f"--project={GCLOUD_PROJECT}",
             f"--region={REGION}", "--to-tags=dev=100"])
        return

    if args.dev and not service_exists():
        # --no-traffic can't be used when creating a service, so its first revision would take all
        # traffic while being the untested dev build.
        sys.exit(f"{SERVICE} doesn't exist yet. Create it with a production deploy first, then re-run with --dev.")

    run([
        "gcloud", "run", "deploy", SERVICE,
        "--quiet",  # answer yes to setup prompts, such as creating the Artifact Registry repo for source builds
        f"--project={GCLOUD_PROJECT}",
        f"--region={REGION}",
        # No Dockerfile here, so Google Cloud buildpacks build the source: they install the dependencies
        # in package-lock.json and run `npm start`, which listens on the port Cloud Run sets in PORT.
        f"--source={SOURCE_DIR}",
        # The Node.js 22 runtime image to build on, which also turns on its automatic security updates.
        "--base-image=nodejs22",
        "--allow-unauthenticated",
        # Scale to zero when idle: a cold start costs the next request about a second, which is cheaper
        # than paying for an idle instance around the clock.
        "--min-instances=0",
        # Caps what a flood of requests can cost, at 10 requests per instance. --max is the service-level
        # limit: 20 instances shared by all revisions that receive a share of the traffic, so an old and a
        # new revision overlapping during a rollout stay within 20 together. It can be changed later with
        # `gcloud run services update --max` without deploying a new revision.
        "--max=20",
        # --max-instances is a per-revision limit, fixed when the revision is created. It also caps a
        # revision that receives no traffic, such as one deployed with --dev, which the service-level
        # limit is not documented to cover: while such a revision exists, its tagged URL can scale to 20
        # more instances.
        "--max-instances=20",
        # Memory and concurrency, from measurements on 2026-12-02 of the service running locally (Node 24,
        # rows read with HTTP Range requests from a local server) on the whole-genome HPRC256 table. For
        # the Asm305 table (2026_12_04_v2, with its per-genome entries), only response sizes were measured,
        # on 2026-12-04 and 2026-12-05: over its 5,576,810 LocusIds the median lookup reads 923 compressed
        # bytes, the 99th percentile 2.8 KB, the largest 1.7 MB (1-144858553-144859417-AGCC, a 23.4 MB
        # response before gzip). The largest response before gzip is 26.9 MB
        # (7-100990920-101004942-GAAA...CAGC, whose lookup reads only 0.7 MB), a sixth larger than the largest
        # HPRC256 one below.
        #   - Lookup sizes over 5,599,767 LocusIds: the median lookup reads 889 compressed bytes, the 99th
        #     percentile 21 KB, the largest 3.2 MB. The largest response is 22.9 MB before gzip
        #     (3-197384047-197392344-TATC...TTAC); 4-155957215-155957229-T gives 22.1 MB, which gzips to
        #     3.1 MB and takes the longest, 1.2 to 1.4 s per lookup.
        #   - Resident memory: 61 MiB after start; 259 MiB after 100 and 306 MiB after 2,000 different
        #     random lookups (330 MiB at most along the way, so it levels off); about 250 MiB after one
        #     largest lookup.
        #   - A lookup holds about 4 to 5 times its response size while it is served (the gunzipped rows,
        #     the JSON text, the bytes being gzipped). With the heap setting below, 10 simultaneous
        #     lookups of each of those two and of the largest by compressed bytes (19-8896462-8896472-CAT)
        #     peaked at 1.19 to 1.22 GiB, and 15 of the 22.9 MB one at 1.70 GiB. For
        #     X-89201358-89208510-ATAT...AAAT (a 20.7 MB response), 20 peaked at 1.7 to 2.0 GiB, 40 at
        #     3.0 GiB and 80 at 4.9 GiB.
        #   - The 10 finished together after 1.5 to 4.2 s on a laptop that gzips on 4 cores; one Cloud Run
        #     CPU should take about 4 times as long, still well inside the 60 s timeout.
        # A concurrency of 10 keeps the worst case near 1.3 GiB (330 MiB after many lookups plus about
        # 970 MiB for 10 of the largest), leaving 2 GiB about a third of headroom. Typical lookups take a
        # few milliseconds (under 80 ms for all 2,000 above), so 10 at a time still serves many per
        # second, and further instances start when more requests arrive.
        "--concurrency=10",
        "--cpu=1",
        "--memory=2Gi",
        # The response text of simultaneous large lookups lives in Node's heap, whose default limit is a
        # fraction of the instance memory. A heap that runs out crashes the process and fails every
        # request it holds: with a 256 MiB old space, 10 simultaneous largest lookups did; with 512 MiB,
        # 20 did. A 1 GiB old space covers 10 with room to spare and stays well inside 2 GiB. This is the
        # service's only environment variable, so --set-env-vars replaces nothing else.
        "--set-env-vars=NODE_OPTIONS=--max-old-space-size=1024",
        "--cpu-boost",
        "--timeout=60s",
    ] + (["--tag=dev", "--no-traffic"] if args.dev else []))

    if not args.dev:
        # A --dev deploy or --promote leaves traffic pinned to a named revision, and while it is,
        # `gcloud run deploy` gives the new revision no traffic, so send it all to the latest.
        run(["gcloud", "run", "services", "update-traffic", SERVICE, f"--project={GCLOUD_PROJECT}",
             f"--region={REGION}", "--to-latest"])


if __name__ == "__main__":
    main()
