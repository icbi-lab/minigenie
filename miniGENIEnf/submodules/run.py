import os 
import subprocess
import shutil
import psutil
import yaml
import re
from datetime import timedelta
from dask_jobqueue import SLURMCluster, PBSCluster, SGECluster, LSFCluster
from dask.distributed import Client, LocalCluster
from miniGENIE import config

class ClusterManager():
    """
    Manages cluster setup and execution of external shell commands using Dask.
    Supports SLURM, PBS, SGE, LSF, and local execution environments.
    """
    def __init__(self):
        """
        Initialize ClusterManager by detecting scheduler and loading config.
        """
        self.scheduler = self._detect_scheduler()
        self.config = config.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'

    def _detect_scheduler(self):
        """
        Create and configure a Dask cluster based on the detected scheduler and configuration.

        Returns:
            Dask cluster object (LocalCluster, SLURMCluster, PBSCluster, etc.)
        """
        if shutil.which("sbatch"):
            return "slurm"        # SLURM workload manager
        elif shutil.which("qsub") and shutil.which("qstat"):
            # Could be PBS or SGE (they both use qsub)
            if shutil.which("pbsnodes"):
                return "pbs"      # PBS/Torque
            elif shutil.which("qconf") or shutil.which("qhost"):
                return "sge"      # Sun Grid Engine
            else:
                return "unknown_qsub"  # Ambiguous qsub-based system
        elif shutil.which("bsub") and shutil.which("lsload"):
            return "lsf"          # IBM Platform LSF
        else:
            return "local"
     

    def get_dask_cluster(self):

        config = self.config.cluster_config()

        print(f"Detected scheduler: {self.scheduler}")

        # Merge default and scheduler-specific config
        default = config.get("default", {})
        specific = config.get(self.scheduler, {})
        cluster_config = {**default, **specific}

        # Parse basic resource settings
        cores = int(cluster_config.get("cores", 1))
        mem_str = cluster_config.get("memory", "2GB")
        walltime = cluster_config.get("walltime", "00:10:00")
        mem_match = re.match(r"(\d+)", mem_str)
        mem_gb = int(mem_match.group(1)) if mem_match else 2

        # Save max per-task limits
        self.max_cpu = cores
        self.max_mem = mem_gb
        self.max_walltime = walltime

        # Attach resource tags for task scheduling
        cluster_config["resources"] = {
            "CPU": self.max_cpu,
            "MEM": self.max_mem,
            "WALLTIME": walltime

        }

        # Cluster initialization based on scheduler
        if self.scheduler == "slurm":
            return SLURMCluster(**cluster_config)
        elif self.scheduler == "pbs":
            return PBSCluster(**cluster_config)
        elif self.scheduler == "sge":
            return SGECluster(**cluster_config)
        elif self.scheduler == "lsf":
            return LSFCluster(**cluster_config)
        elif self.scheduler == "local":
            # Auto-detect local resources and set limits accordingly
            n_cores = psutil.cpu_count(logical=False) or 2
            mem_bytes = psutil.virtual_memory().total

            n_workers = cluster_config.get("n_workers", max(1, n_cores // 2))
            threads_per_worker = cluster_config.get("threads_per_worker", cores)
            memory_limit = cluster_config.get("memory_limit", mem_str)
            max_allowed_mem_gb = int(mem_bytes / (2 * 1024 ** 3))

            if mem_gb > max_allowed_mem_gb:
                self.config.logger.warning(
                    f"Configured memory ({mem_gb}GB) exceeds 50% of system memory ({max_allowed_mem_gb}GB). "
                    f"Using {max_allowed_mem_gb}GB instead."
                )
                mem_gb = max_allowed_mem_gb
                memory_limit = f"{mem_gb}GB"

            # Create local cluster
            cluster = LocalCluster(
                n_workers=n_workers,
                threads_per_worker=threads_per_worker,
                memory_limit=memory_limit,
                resources={
                    "CPU": threads_per_worker,
                    "MEM": mem_gb,
                    "WALLTIME": walltime
                }
            )
            # Adjust max limits to match actual local configuration
            self.max_cpu = threads_per_worker
            self.max_mem = mem_gb

        else:
            raise RuntimeError("Unsupported or undetected scheduler.")

        return cluster

    def run_external_command(self,command,cpu,mem_gb,walltime=None):
        """
        Run a shell command as a Dask task, with resource constraints.

        Args:
            command (str): Shell command to run (passed to subprocess).
            cpu (int): Number of requested CPU cores.
            mem_gb (int): Amount of memory in GB.
            walltime (str, optional): Max runtime in HH:MM:SS format.

        Returns:
            dict: Dictionary with keys: 'returncode', 'stdout', and 'stderr'.
        """

        def parse_walltime(wt):
            """
            Convert walltime string to timedelta object.
            """
            h, m, s = map(int, wt.split(":"))
            return timedelta(hours=h, minutes=m, seconds=s)
        
        def _run_cmd(cmd):
            """
            Internal function submitted to Dask that runs the external command.
            """
            result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
            return {
                "returncode": result.returncode,
                "stdout": result.stdout.strip(),
                "stderr": result.stderr.strip()
            }

        # Start or reuse Dask cluster
        cluster = self.get_dask_cluster()
        if hasattr(cluster, "scale"):
            cluster.scale(1)

        client = Client(cluster)

        # Clamp requested resources to system limits
        requested_cpu = min(cpu, self.max_cpu)
        requested_mem = min(mem_gb, self.max_mem)

        # Determine walltime with fallback to max_walltime
        if walltime:
            try:
                if parse_walltime(walltime) > parse_walltime(self.max_walltime):
                    self.config.logger.warning(
                        f"Requested walltime ({walltime}) exceeds max allowed ({self.max_walltime}); using max instead."
                    )
                    requested_walltime = self.max_walltime
                else:
                    requested_walltime = walltime
            except Exception as e:
                self.config.logger.warning(f"Invalid walltime format '{walltime}': {e}; using max.")
                requested_walltime = self.max_walltime
        else:
            requested_walltime = self.max_walltime

        # Warn if requested resources exceed limits
        if cpu > self.max_cpu or mem_gb > self.max_mem:
            self.config.logger.warning(
                f"Requested resources (CPU={cpu}, MEM={mem_gb}GB) exceed allowed limits "
                f"(CPU={self.max_cpu}, MEM={self.max_mem}GB). Using maximum allowed."
            )
        
        try:
            # Submit external command with resource requirements
            future = client.submit(
                _run_cmd,
                command,
                resources={
                    "CPU": requested_cpu,
                    "MEM": requested_mem,
                    "WALLTIME": requested_walltime
                }
            )
            result = future.result()

            # Log and return output
            if result["returncode"] != 0:
                self.config.logger.error(f"Command failed: {command}")
                self.config.logger.error(f"STDERR:\n{result['stderr']}")
            else:
                self.config.logger.info(f"Command succeeded: {command}")
                self.config.logger.info(f"STDOUT:\n{result['stdout']}")

            return result

        except Exception as e:
            self.config.logger.error(f"Error while executing external command: {e}")
            raise

        finally:
            # Clean up Dask resources
            client.close()
            cluster.close()