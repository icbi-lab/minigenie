import argparse
import os

class SharedConfig:
    _instance = None

    def __new__(cls, *args, **kwargs):
        if cls._instance is None:
            cls._instance = super().__new__(cls, *args, **kwargs)
            cls._instance._args = None  # Backing field for args
        return cls._instance

    @property
    def args(self):
        if self._args is None:
            raise AttributeError("SharedConfig 'args' has not been initialized.")
        return self._args

    @args.setter
    def args(self, value):
        if not isinstance(value, argparse.Namespace):
            raise TypeError("SharedConfig 'args' must be an argparse.Namespace object.")
        self._args = value

    @property
    def workdir(self):
        if self.args.workdir:
            workdir = self.args.workdir
            os.makedirs(workdir, exist_ok=True)  # Create the directory if it doesn't exist
        else:
            workdir = f'{self.args.output_dir}work/'
            os.makedirs(workdir, exist_ok=True)  # Create the directory if it doesn't exist
        return workdir
