import glob, os
P = os.environ.get("PROJECT_ROOT", ".")
paths = sorted(glob.glob(f"{P}/genomes_hq/*/*.fna"))
done = {os.path.basename(p) for p in glob.glob(f"{P}/genomes/*.fna")} |        {os.path.basename(p) for p in glob.glob(f"{P}/genomes_mag/*.fna")}
new = [p for p in paths if os.path.basename(p) not in done]
with open(f"{P}/inputs/tier_a_all7.txt", "w") as fh:
    fh.write("\n".join(new) + "\n")
print(f"new high-quality genomes queued: {len(new):,}")
