COMPILER=gcc

all: main

main: test.c
	${COMPILER} -O3 -march=native -ffast-math test.c -c -lm
	${COMPILER} -O3 -march=native -ffast-math test.c -o main -lm

image:
	docker build -t vanleer_gcc .

container:
	docker run -it vanleer_gcc

clean:
	rm -f main main_musl
