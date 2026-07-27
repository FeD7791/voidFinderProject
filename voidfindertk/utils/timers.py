import time
from pathlib import Path
from functools import wraps
from datetime import datetime


def timer(output_dir_attr):
    def decorator(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            start = time.perf_counter()

            result = func(self, *args, **kwargs)

            elapsed = time.perf_counter() - start

            output_dir = Path(getattr(self, output_dir_attr))
            output_dir.mkdir(parents=True, exist_ok=True)

            message = (
                f"{datetime.now():%Y-%m-%d %H:%M:%S} | "
                f"{type(self).__name__}.{func.__name__} | "
                f"{elapsed:.4f} s"
            )

            print(message)

            log_file = output_dir / "execution_times.log"

            with log_file.open("a") as f:
                f.write(message + "\n")

            return result

        return wrapper

    return decorator