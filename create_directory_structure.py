from pathlib import Path

def build_directories():
    # 1. Get user inputs
    base_dir_name = input("Enter the name of (or path) of the main directory: ").strip()
    sub_prefix = input("Enter a prefix for the subdirectories (default: 'subfolder'): ").strip() or "subfolder"

    while True:
        try:
            num_subs = int(input("How many subdirectories do you want to create? "))
            if num_subs < 0:
                print("Please enter a positive number.")
                continue
            break
        except ValueError:
            print("Invalid input. Please enter a whole number.")

    # 2. Create the main directory
    base_path = Path(base_dir_name)
    base_path.mkdir(parents=True, exist_ok=True)
    print(f"\nCreated min directory: {base_path.resolve()}")

    # 3. Create the subdirectories
    #zfill pads numbers with leading zeros for clean sorting
    padding = len(str(num_subs))
    for i in range(1, num_subs + 1):
        folder_name = f"{sub_prefix}_{str(i).zfill(padding)}"
        sub_path = base_path / folder_name
        sub_path.mkdir(exist_ok=True)
        print(f"  Created: {folder_name}")

    print("\nDone!")


if __name__ == "__main__":
    build_directories()
